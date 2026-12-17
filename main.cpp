#include<string>
#include<vector>
#include "PlungingMotion.h"
using namespace std;

int main(int argc, char *argv[]) {
    string dataconfigue("dataconfigue");
    int mode = 0;
    for(int c=1; c<argc; ++c) {
        if(0==string("data").compare(argv[c])) {
            dataconfigue = argv[c+1];
        }
        if(0==string("exp").compare(argv[c])) {
            mode = 1;
        }
        if(0==string("airfoil").compare(argv[c])) {
            mode = 2;
        }
    }
    PlungingMotion plungdata(dataconfigue);
    int dir = 1;
    for(int c=1; c<argc; ++c) {
        if(0==string("processinverse").compare(argv[c])) {
            dir = -1;
        }
    }
    if(mode==1) {
        if(plungdata.ProcessEXPWingData(dir) < 0) return 1;
    } else if(mode==0) {
        if(plungdata.ProcessCFDWingData(dir) < 0) return 1;
    } else if(mode==2) {
        if(plungdata.ProcessCFDAirfoilData(dir) < 0) return 1;
    }
    printf("finished\n");
    return 0;
}