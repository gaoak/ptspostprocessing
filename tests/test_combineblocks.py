#!/usr/bin/env python3
"""End-to-end checks using independent FSILBM3D fixtures and Tecplot decoding.
Run: python3 tests/test_combineblocks.py /path/to/CombineBlocks
Only Python standard library is needed; all generated files are temporary.
"""
import array
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

EXE = str(Path(sys.argv.pop(1)).resolve())


def block(ident, n, h, lo, bc=(103,)*6):
    return dict(id=ident, n=n, h=h, lo=lo, bc=bc)


def fixture(folder, blocks, function):
    lines = ['# fixture with Fortran exponents and trailing annotations', 'FluidBlocks', str(len(blocks))]
    for b in blocks:
        lines += [f'{b["id"]} 1 0 1  trailing comment',
                  ' '.join(map(str, b['n'])),
                  ' '.join(f'{x:.15E}'.replace('E', 'D') for x in (b['h'], *b['lo'])),
                  ' '.join(map(str, b['bc'])), '0 '*10, '=================']
        with (folder / f'Flow_b{b["id"]:03d}').open('wb') as f:
            f.write(struct.pack('=4i4d', *b['n'], b['id'], *b['lo'], b['h']))
            # Fortran stores z fastest and writes one complete field at a time.
            for field in range(4):
                values = array.array('f')
                for i in range(b['n'][0]):
                    for j in range(b['n'][1]):
                        for k in range(b['n'][2]):
                            p = [b['lo'][d] + a*b['h'] for d, a in enumerate((i,j,k))]
                            values.append(function(b, p)[field])
                values.tofile(f)
    (folder/'inFlow.dat').write_text('\n'.join(lines)+'\nENDFluidBlocks\n')


def tecplot(path):
    """Read the supported single-zone format, validating all precision tags."""
    with path.open('rb') as f:
        def get(fmt):
            return struct.unpack('='+fmt, f.read(struct.calcsize('='+fmt)))
        def string():
            chars=[]
            while True:
                c=get('i')[0]
                if c==0:
                    return ''.join(chars)
                chars.append(chr(c))
        assert f.read(8)==b'#!TDV112'
        assert get('2i')==(1,0)
        string()
        nv=get('i')[0]
        names=[string() for _ in range(nv)]
        assert get('f')==(299.,)
        string()
        get('2i'); get('d')
        assert get('5i')==(-1,0,0,0,0)
        n=get('3i')
        assert get('i2f')==(0,357.,299.)
        assert get(f'{nv}i')==(2,)*nv, 'output is not float64'
        assert get('3i')==(0,0,-1)
        bounds=[get('2d') for _ in names]
        data={}
        np=math.prod(n)
        for name, bound in zip(names, bounds):
            a=array.array('d'); a.fromfile(f,np)
            assert all(math.isfinite(v) for v in a)
            assert (min(a),max(a))==bound
            data[name]=a
        assert not f.read(), 'extra zones or trailing data'
        assert names==['x','y','z','p','u','v','w','W_x','W_y','W_z','Q']
        return n,data


class CombineTest(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='combineblocks-test-')
        self.path=Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def run_combine(self, *args, error=None):
        output=self.path/'out.plt'
        result=subprocess.run([EXE,str(self.path/'inFlow.dat'),str(self.path/'Flow'),
                               '--output',str(output),*args],capture_output=True,text=True,timeout=60)
        if error:
            self.assertNotEqual(result.returncode,0)
            self.assertIn(error,result.stderr)
            return
        self.assertEqual(result.returncode,0,result.stderr)
        return tecplot(output)

    def test_nested_three_levels_and_interfaces(self):
        # Unsorted nonconsecutive IDs: hierarchy must come from geometry.
        root=block(7,(9,9,9),.5,(0,0,0))
        fine=block(3,(9,9,9),.25,(1,1,1),(0,)*6)
        finer=block(9,(9,9,9),.125,(1.5,1.5,1.5),(0,)*6)
        def solution(b,p):
            x,y,z=p
            # All covered coarse nodes, including faces, are deliberately bad.
            if (b['id']==7 and all(1<=q<=3 for q in p)) or (
                b['id']==3 and all(1.5<=q<=2.5 for q in p)):
                return [float('nan')]*4
            return [x+2*y+3*z,-y,x,0.]
        fixture(self.path,[finer,root,fine],solution)
        n,data=self.run_combine('--N','33,33,33','--order','4')
        self.assertEqual(n,(33,33,33))
        for i in range(math.prod(n)):
            self.assertAlmostEqual(data['p'][i],data['x'][i]+2*data['y'][i]+3*data['z'][i],places=11)
            self.assertAlmostEqual(data['u'][i],-data['y'][i],places=11)
            self.assertAlmostEqual(data['v'][i],data['x'][i],places=11)
            self.assertAlmostEqual(data['W_z'][i],2.,places=10)
            self.assertAlmostEqual(data['Q'][i],1.,places=10)
            self.assertAlmostEqual(data['W_x'][i],0.,places=10)
            self.assertAlmostEqual(data['W_y'][i],0.,places=10)
        # Filter keeps this affine field exactly, including nonperiodic ends.
        _,smooth=self.run_combine('--N','17,17,17','--sigma','.25')
        self.assertLess(max(abs(v-2.) for v in smooth['W_z']),1.e-10)

    def test_fine_priority_between_coincident_nodes(self):
        # Fine-only signal vanishes at every coarse node: coarse interpolation
        # cannot reproduce it even after interface synchronization.
        blocks=[block(1,(5,5,5),1.,(0,0,0)),block(2,(5,5,5),.5,(1,1,1),(0,)*6)]
        def values(b,p):
            signal=1. if b['id']==2 and abs(p[0]-1.5)<1.e-12 else 0.
            return [signal,0.,0.,0.]
        fixture(self.path,blocks,values)
        _,data=self.run_combine('--N','9,9,9')
        for x,y,z,p in zip(data['x'],data['y'],data['z'],data['p']):
            self.assertEqual(p,1. if x==1.5 and 1<=y<=3 and 1<=z<=3 else 0.)

    def test_periodic_seam_and_filtered_derivatives(self):
        b=block(1,(5,5,4),1.,(0,0,0),(103,103,103,103,301,301))
        fixture(self.path,[b],lambda b,p:[0.,math.sin(math.pi*p[2]/2),0.,0.])
        n,data=self.run_combine('--N','5,5,33','--range','0,4,0,4,-4,16')
        def wave(z):
            z=z%4
            j=int(z)
            values=[0.,1.,0.,-1.,0.]
            return values[j]*(1-(z-j))+values[j+1]*(z-j)
        for z,u,wy in zip(data['z'],data['u'],data['W_y']):
            self.assertAlmostEqual(u,wave(z),places=12)
            self.assertAlmostEqual(wy,wave(z+.5)-wave(z-.5),places=12)
        _,smooth=self.run_combine('--N','5,5,33','--range','0,4,0,4,-4,16','--sigma','0.5')
        weights=[math.exp(-.5*j*j) for j in range(-5,6)]
        def filtered(z):
            return sum(w*wave(z+.5*j) for j,w in zip(range(-5,6),weights))/sum(weights)
        for z,u,wy in zip(smooth['z'],smooth['u'],smooth['W_y']):
            self.assertAlmostEqual(u,filtered(z),places=11)
            self.assertAlmostEqual(wy,filtered(z+.5)-filtered(z-.5),places=11)
        self.assertEqual(n,(5,5,33))

    def test_quasi2d_periodic_blocks_and_defaults(self):
        bc=(103,103,103,103,301,301)
        fixture(self.path,[block(1,(5,5,1),1.,(0,0,0),bc),
                           block(2,(5,5,2),.5,(1,1,0),(0,0,0,0,301,301))],
                lambda b,p:[p[0],-p[1],p[0],0.])
        n,data=self.run_combine()
        self.assertEqual(n,(9,9,3)) # complete period N*dh, including endpoint
        self.assertLess(max(abs(v-2) for v in data['W_z']),1.e-12)
        self.run_combine('--N','5,5,3','--range','-0.01,4,0,4,0,1',error='non-periodic')

    def test_overlapping_extension_connection(self):
        # Fine block extends past parent, sharing one coarse cell. BC 0/1
        # identifies the parent even though geometric containment is false.
        coarse=block(1,(5,5,5),1.,(0,0,0),(103,1,103,103,103,103))
        fine=block(2,(7,9,9),.5,(3,0,0),(0,103,103,103,103,103))
        fixture(self.path,[fine,coarse],lambda b,p:[sum(p),-p[1],p[0],0.])
        n,data=self.run_combine('--N','13,9,9')
        self.assertEqual(max(data['x']),6.)
        self.assertLess(max(abs(v-2.) for v in data['W_z']),1.e-12)
        self.assertEqual(n,(13,9,9))

    def test_bad_inputs(self):
        b=block(1,(5,5,5),1.,(0,0,0))
        fixture(self.path,[b],lambda b,p:[0.]*4)
        self.run_combine('--N','1,5,5',error='zero-length')
        self.run_combine('--sigma','-1',error='sigma')
        self.run_combine('--order','3',error='order')
        self.run_combine('--N','5,5',error='invalid numeric list')
        self.run_combine('--N',error='missing value')
        with (self.path/'Flow_b001').open('r+b') as f:
            f.write(struct.pack('=i',6))
        self.run_combine(error='dimensions/origin')
        fixture(self.path,[b],lambda b,p:[0.]*4)
        with (self.path/'Flow_b001').open('r+b') as f:
            f.truncate(50)
        self.run_combine(error='file size')
        (self.path/'Flow_b001').unlink()
        self.run_combine(error='cannot open')


if __name__=='__main__':
    unittest.main()
