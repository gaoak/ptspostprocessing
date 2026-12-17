#include<iostream>
#include<iomanip>
#include<map>
#include "FileIO.h"
#include "Util.h"
#include "LBMData.h"
static float EOHMARKER = 357.0f;

static float ZONEMARKER = 299.0f;

int OutputCSV(const std::string filename, const std::vector<std::string> &variables,
                 const std::vector<int> &N, const std::vector<std::vector<double> > &data) {
    std::ofstream file(filename.c_str());
    if(!file.is_open()) {
        printf("error: unable to open file %s\n", filename.c_str());
        return -1;
    }
    file << "# ";
    for(int i=0; i<(int)variables.size(); ++i) {
        file << variables[i];
        if(i!=(int)variables.size()-1) {
            file << ",";
        } else {
            file << "\n";
        }
    }
    file << std::scientific << std::setprecision(16);
    int Np = 1;
    for(size_t i=0; i<N.size(); ++i) {
        Np *= N[i];
    }
    for(int index=0; index<Np; ++index) {
        for(int v=0; v<(int)data.size(); ++v) {
            file << data[v][index];
            if(v!=(int)data.size()-1) {
                file << ",";
            } else {
                file << "\n";
            }
        }
    }
    file.close();
    return Np;
}

int ParserCSVHeader(const char * header, std::vector<std::string> &vars) {
    int i = 0;
    for(; header[i]=='#' || header[i]==' '; ++i);
    std::string varList = header + i;
    parserString(varList.c_str(), vars, ',');
    return vars.size();
}

int OutputTec360_ascii(const std::string filename, const std::vector<std::string> &variables, const std::vector<std::vector<double> > &data)
{
    if(variables.empty()) {
        printf("error: no variables to output in %s\n", filename.c_str());
        return -1;
    }
    std::string varlist = variables[0];
    for(size_t i=1; i<variables.size(); ++i) {
        varlist += "," + variables[i];
    }
    std::ofstream ofile(filename.c_str());
    if(!ofile.is_open()) {
        printf("error: unable to open file %s\n", filename.c_str());
        return -1;
    }
    ofile << "variables = " << varlist << std::endl;
    int Np = 0;
    if(data.size()) {
        Np = data[0].size();
    }
    for(int i=0; i<Np; ++i) {
        for(size_t j=0; j<data.size(); ++j) {
            ofile << data[j][i] << " ";
        }
        ofile << "\n";
    }
    ofile.close();
    return 0;
}

int OutputTec360_ascii(const std::string filename, const std::vector<std::string> &variables,
                 const std::vector<int> &rawN, const std::vector<std::vector<double> > &data,
                 int isdouble)
{
    (void)isdouble;
    if(variables.empty()) {
        printf("error: no variables to output in %s\n", filename.c_str());
        return -1;
    }
    std::vector<int> N = rawN;
    for(size_t i=N.size(); i<3; ++i) {
        N.push_back(1);
    }
    std::string varlist = variables[0];
    for(size_t i=1; i<variables.size(); ++i) {
        varlist += "," + variables[i];
    }
    std::ofstream ofile(filename.c_str());
    if(!ofile.is_open()) {
        printf("error: unable to open file %s\n", filename.c_str());
        return -1;
    }
    ofile << "variables = " << varlist << std::endl;
    ofile << "zone I = " << N[0] << ", J = " << N[1] << ", K = " << N[2] << std::endl;
    int Np = N[0] * N[1] * N[2];
    for(int i=0; i<Np; ++i) {
        for(size_t j=0; j<data.size(); ++j) {
            ofile << data[j][i] << " ";
        }
        ofile << "\n";
    }
    ofile.close();
    return 0;
}

int BinaryWrite(std::ofstream &ofile, std::string str) {
    int tmp = 0;
    for(size_t i=0; i<str.size(); ++i) {
        tmp = str[i];
        ofile.write((char*)&tmp, 4);
    }
    tmp = 0;
    ofile.write((char*)&tmp, 4);
    return 4;
}

int OutputTec360_binary(const std::string filename, const std::vector<std::string> &variables,
                 const std::vector<int> &rawN, const std::vector<std::vector<double> > &data,
                 int isdouble)
{
    std::vector<int> N = rawN;
    for(int i=N.size(); i<3; ++i) {
        N.push_back(1);
    }
    std::ofstream odata;
    odata.open(filename, std::ios::binary);
    if(!odata.is_open())
    {
        printf("error unable to open file %s\n", filename.c_str());
        return -1;
    }
    char tecplotversion[] = "#!TDV112";
    odata.write((char*)tecplotversion, 8);
    int value1 = 1;
    odata.write((char*)&value1, 4);
    int filetype = 0;
    odata.write((char*)&filetype, 4);
    //read file title and variable names
    std::string filetitle = "";
    BinaryWrite(odata, filetitle);
    int nvar = variables.size();
    odata.write((char*)&nvar, 4);//number of variables
    std::vector<std::string> vartitle;
    for(int i=0; i<nvar; ++i)
    {
        BinaryWrite(odata, variables[i]);
    }
    float zonemarker299I = ZONEMARKER;
    odata.write((char*)&zonemarker299I, 4);
    //zone title
    std::string zonetitle("ZONE 0");
    BinaryWrite(odata, zonetitle);
    int parentzone = -1;
    odata.write((char*)&parentzone, 4);
    int strandid = -1;
    odata.write((char*)&strandid, 4);
    double soltime = 0.0;
    odata.write((char*)&soltime, 8);
    int unused = -1;
    odata.write((char*)&unused, 4);
    int zonetype = 0;
    odata.write((char*)&zonetype, 4);
    int zero = 0;
    odata.write((char*)&zero, 4);
    odata.write((char*)&zero, 4);
    odata.write((char*)&zero, 4);
    for(int i=0; i<3; ++i) {
        int tmp = N[i];
        odata.write((char*)&tmp, 4);
    }

    odata.write((char*)&zero, 4);
    float eohmarker357 = EOHMARKER;
    odata.write((char*)&eohmarker357, 4);
    float zonemarker299II = ZONEMARKER;
    odata.write((char*)&zonemarker299II, 4);
    std::vector<int> binarydatatype(nvar, 1 + (isdouble>0));
    odata.write((char*)binarydatatype.data(), 4*nvar);
    odata.write((char*)&zero, 4);
    odata.write((char*)&zero, 4);
    int minus1 = -1;
    odata.write((char*)&minus1, 4);
    
    int datanumber, datasize;
    datanumber = N[0] * N[1] * N[2];
    datasize = N[0] * N[1] * N[2] * 4;
    for(int i=0; i<nvar; ++i) {
        double minv = 0., maxv=1.;
        maxv = data[i][FindMax<double>(datanumber, data[i].data())];
        minv = data[i][FindMin<double>(datanumber, data[i].data())];
        odata.write((char*)&minv, 8);
        odata.write((char*)&maxv, 8);
    }

    std::vector<float> vardata(datanumber);
    for(int i=0; i<nvar; ++i) {
        if(isdouble) {
            odata.write((char*)data[i].data(), datasize * 2);
        } else {
            std::vector<float> fdata(datanumber);
            for(int j=0; j<datanumber; ++j) {
                fdata[j] = data[i][j];
            }
            odata.write((char*)fdata.data(), datasize);
        }
    }
    odata.close();
    return 0;
}

int GetVariableMap(std::vector<std::string> variables, std::map<int, int> &target) {
    std::vector<std::string> tmpv = variables;
    int ncoor = 0;
    for(int i=0; i<(int)tmpv.size(); ++i) {
        if(tmpv[i].compare("x")==0 || tmpv[i].compare("X")==0) {
            variables[0] = tmpv[i];
            tmpv[i] = "";
            target[i] = 0;
            ++ncoor;
        }
        if(tmpv[i].compare("y")==0 || tmpv[i].compare("Y")==0) {
            variables[1] = tmpv[i];
            tmpv[i] = "";
            target[i] = 1;
            ++ncoor;
        }
        if(tmpv[i].compare("z")==0 || tmpv[i].compare("Z")==0) {
            variables[2] = tmpv[i];
            tmpv[i] = "";
            target[i] = 2;
            ++ncoor;
        }
    }
    variables.resize(ncoor);
    for(size_t i=0; i<tmpv.size(); ++i) {
        if(tmpv[i].size()) {
            target[i] = variables.size();
            variables.push_back(tmpv[i]);
        }
    }
    return ncoor;
}

int InputCSV(const std::string filename, std::vector<std::string> &variables,
                 std::vector<int> &N, std::vector<std::vector<double> > &data, int &isdouble,
                 std::map<int, int> &vm) {
    std::ifstream file(filename.c_str());
    if(!file.is_open()) {
        printf("error: unable to open file %s\n", filename.c_str());
        return -1;
    }
    if(N.empty()) {
        printf("error: CSV input requires the grid size N to be set before reading %s\n",
               filename.c_str());
        return -1;
    }
    int Np = 1;
    for(size_t i=0; i<N.size(); ++i) {
        if(N[i] <= 0) {
            printf("error: illegal grid size in %s\n", filename.c_str());
            return -1;
        }
        Np *= N[i];
    }
    char buffer[1000];
    std::vector<double> value;
    file.getline(buffer, sizeof(buffer));
    variables.clear();
    int vcount = ParserCSVHeader(buffer, variables);
    vm.clear();
    int ncoor = GetVariableMap(variables, vm);
    data.resize(vcount);
    for(int i=0; i<vcount; ++i) {
        data[i].resize(Np);
    }

    int index = 0;
    while(file.getline(buffer, sizeof(buffer))) {
        parserDouble(buffer, value);
        if((int)value.size() < vcount) {
            continue;
        }
        if(index >= Np) {
            printf("error: too many rows in CSV file %s\n", filename.c_str());
            return -1;
        }
        for(int i=0; i<vcount; ++i) {
            data[i][index] = value[i];
        }
        ++index;
    }
    if(index != Np || vcount == 0) {
        printf("error: incomplete CSV file %s\n", filename.c_str());
        return -1;
    }
    file.close();
    isdouble = 1;
    return ncoor;
}

int InputPoints_ascii(const std::string filename, std::vector<std::vector<double> > &data) {
    std::ifstream file(filename.c_str());
    if(!file.is_open()) {
        printf("error: unable to open file %s\n", filename.c_str());
        return -1;
    }
    data.clear();
    char buffer[1000];
    while(file.getline(buffer, sizeof(buffer))) {
        if(!startWithNumber(buffer, sizeof(buffer))) {
            continue;
        }
        std::vector<double> value;
        parserDouble(buffer, value);
        if(data.size()==0) {
            data.resize(value.size());
        }
        if(value.size() < data.size()) {
            printf("error: inconsistent column number in line file %s\n", filename.c_str());
            continue;
        }
        for(size_t i=0; i<data.size(); ++i) {
            data[i].push_back(value[i]);
        }
    }
    file.close();
    std::cout << "Read file " << filename << std::endl;
    return data.size();
}

/***
 * Input: filename
 * Output:
 * N: structured data size Nx Ny Nz
 * data: data
 * isdouble: data type
 * variables is reordered as vm[place in data] = place in variable
 * variables starts with x, y, z, ...
***/
int InputTec360_binary(const std::string filename, std::vector<std::string> &variables,
                 std::vector<int> &N, std::vector<std::vector<double> > &data, int &isdouble,
                 std::map<int, int> &vm) {
    std::ifstream indata;
    indata.open(filename, std::ios::binary);
    if(!indata.is_open())
    {
        printf("error unable to open file %s\n", filename.c_str());
        return -1;
    }
    char tecplotversion[8];
    indata.read((char*)tecplotversion, 8);
    int value1;
    indata.read((char*)&value1, 4);
    int filetype;
    indata.read((char*)&filetype, 4);
    //read file title and variable names
    int tempi;
    std::string filetitle;
    while(1)
    {
        if(!indata.read((char*)&tempi, 4)) {
            printf("error: truncated Tecplot file %s\n", filename.c_str());
            return -1;
        }
        if(tempi==0) break;
        char c = tempi;
        filetitle.push_back(c);
    }
    int nvar;
    if(!indata.read((char*)&nvar, 4) || nvar <= 0) {
        printf("error: invalid variable count in %s\n", filename.c_str());
        return -1;
    }
    variables.clear();
    for(int i=0; i<nvar; ++i)
    {
        std::string vname;
        while(1)
        {
            if(!indata.read((char*)&tempi, 4)) {
                printf("error: truncated Tecplot file %s\n", filename.c_str());
                return -1;
            }
            if(tempi==0) break;
            char c = tempi;
            vname.push_back(c);
        }
        variables.push_back(vname);
    }
    float zonemarker299I=0.0f;
    bool found = false;
    while(indata.read((char*)&zonemarker299I, 4)) {
        if(zonemarker299I == ZONEMARKER) {
            found = true;
            break;
        }
    }
    if(!found) {
        printf("error: zone marker not found in %s\n", filename.c_str());
        return -1;
    }
    //zone title
    std::string zonentitle;
    while(1)
    {
        if(!indata.read((char*)&tempi, 4)) {
            printf("error: truncated Tecplot file %s\n", filename.c_str());
            return -1;
        }
        if(tempi==0) break;
        char c = tempi;
        zonentitle.push_back(c);
    }
    int parentzone;
    indata.read((char*)&parentzone, 4);
    int strandid;
    indata.read((char*)&strandid, 4);
    double soltime;
    indata.read((char*)&soltime, 8);
    int unused;
    indata.read((char*)&unused, 4);
    int zonetype;
    indata.read((char*)&zonetype, 4);
    int zero;
    indata.read((char*)&zero, 4);
    indata.read((char*)&zero, 4);
    indata.read((char*)&zero, 4);
    N.resize(3);
    indata.read((char*)N.data(), 3*4);
    indata.read((char*)&zero, 4);
    float eohmarker357=0.0f;
    found = false;
    while(indata.read((char*)&eohmarker357, 4)) {
        if(eohmarker357 == EOHMARKER) {
            found = true;
            break;
        }
    }
    if(!found) {
        printf("error: end-of-header marker not found in %s\n", filename.c_str());
        return -1;
    }
    float zonemarker299II = 0.0f;
    found = false;
    while(indata.read((char*)&zonemarker299II, 4)) {
        if(zonemarker299II == ZONEMARKER) {
            found = true;
            break;
        }
    }
    if(!found) {
        printf("error: data zone marker not found in %s\n", filename.c_str());
        return -1;
    }
    std::vector<int> binarydatatype(nvar);
    indata.read((char*)binarydatatype.data(), 4*nvar);
    isdouble = binarydatatype[0] == 2;
    indata.read((char*)&zero, 4);
    indata.read((char*)&zero, 4);
    int minus1;
    indata.read((char*)&minus1, 4);

    for(int i=0; i<nvar; ++i) {
        double minv, maxv;
        indata.read((char*)&minv, 8);
        indata.read((char*)&maxv, 8);
    }
    if(!indata) return -1;
    //copy data
    vm.clear();
    int ncoor = GetVariableMap(variables, vm);
    int Np, datasize;
    Np = N[0] * N[1] * N[2];
    datasize = Np * 4;
    data.resize(nvar);
    for(int i=0; i<nvar; ++i) {
        data[i].resize(Np);
    }
    for(int i=0; i<nvar; ++i) {
        if(binarydatatype[i] == 2) {
            if(!indata.read((char*)data[i].data(), datasize * 2)) return -1;
        } else if(binarydatatype[i] == 1) {
            std::vector<float> vardata(Np);
            if(!indata.read((char*)vardata.data(), datasize)) return -1;
            for(int j=0; j<Np; ++j) {
                data[i][j] = vardata[j];
            }
        } else {
            printf("error: unsupported data type %d in %s\n",
                   binarydatatype[i], filename.c_str());
            indata.close();
            return -1;
        }
    }
    indata.close();
    return ncoor;
}

int Load_FSILBM2DZone(std::ifstream &indata, const std::vector<int> &N,
    std::vector<std::vector<double> > &data) {
    if(N.size() < 3) {
        printf("error: LBM zone grid size must contain 3 entries\n");
        return -1;
    }
    float zonemarker299I=0.0f;
    bool found = false;
    while(indata.read((char*)&zonemarker299I, 4)) {
        if(zonemarker299I == ZONEMARKER) {
            found = true;
            break;
        }
    }
    if(!found) {
        printf("error: zone marker not found in LBM file\n");
        return -1;
    }
    std::vector<int> binarydatatype;
    int type;
    while(1)
    {
        if(!indata.read((char*)&type, 4)) {
            printf("error: truncated LBM file\n");
            return -1;
        }
        if(type==1 || type==2)
        {
            binarydatatype.push_back(type);
        }
        else
        {
            break;
        }
    }
    if(binarydatatype.empty()) {
        printf("error: no data types found in LBM file\n");
        return -1;
    }
    if(!indata.read((char*)&type, 4)) {
        printf("error: truncated LBM file\n");
        return -1;
    }
    int Np, datanum;
    Np = N[0] * N[1] * N[2];
    data.resize(binarydatatype.size());
    for(size_t i=0; i<binarydatatype.size(); ++i) {
        data[i].resize(Np);
    }
    datanum = Np * binarydatatype.size();
    bool allDouble = true;
    bool allFloat = true;
    for(size_t n=0; n<binarydatatype.size(); ++n) {
        if(binarydatatype[n] == 2) allFloat = false;
        else if(binarydatatype[n] == 1) allDouble = false;
        else {
            printf("error: unsupported data type %d in LBM file\n", binarydatatype[n]);
            return -1;
        }
    }
    if(allDouble) {
        std::vector<double> vardata(datanum);
        if(!indata.read((char*)vardata.data(), datanum * 8)) {
            printf("error: truncated LBM file\n");
            return -1;
        }
        int count0 = -1;
        for(int k=0; k<Np; ++k) {
            for(size_t n=0; n<binarydatatype.size(); ++n) {
                data[n][k] = vardata[++count0];
            }
        }
    } else if(allFloat) {
        std::vector<float> vardata(datanum);
        if(!indata.read((char*)vardata.data(), datanum * 4)) {
            printf("error: truncated LBM file\n");
            return -1;
        }
        int count0 = -1;
        for(int k=0; k<Np; ++k) {
            for(size_t n=0; n<binarydatatype.size(); ++n) {
                data[n][k] = vardata[++count0];
            }
        }
    } else {
        for(int k=0; k<Np; ++k) {
            for(size_t n=0; n<binarydatatype.size(); ++n) {
                if(binarydatatype[n] == 2) {
                    double v = 0.;
                    if(!indata.read((char*)&v, 8)) {
                        printf("error: truncated LBM file\n");
                        return -1;
                    }
                    data[n][k] = v;
                } else {
                    float v = 0.f;
                    if(!indata.read((char*)&v, 4)) {
                        printf("error: truncated LBM file\n");
                        return -1;
                    }
                    data[n][k] = v;
                }
            }
        }
    }
    return 0;
}

int InputTec360_FSILBM2D(const std::string filename, std::vector<DataPack> &zones) {
    std::ifstream indata;
    indata.open(filename, std::ios::binary);
    if(!indata.is_open())
    {
        printf("error unable to open file %s\n", filename.c_str());
        return -1;
    }
    float eohmarker357=0.0f;
    bool found = false;
    while(indata.read((char*)&eohmarker357, 4)) {
        if(eohmarker357 == EOHMARKER) {
            found = true;
            break;
        }
    }
    if(!found) {
        printf("error: end-of-header marker not found in %s\n", filename.c_str());
        return -1;
    }

    for(auto &z : zones) {
        if(Load_FSILBM2DZone(indata, z.N, z.data) < 0) {
            indata.close();
            return -1;
        }
    }

    indata.close();
    return 0;
}
