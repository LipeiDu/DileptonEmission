// Test adapter: exercise production table loading, interpolation and local rates.
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include "QGP_NLO.h"

int approx_rho(void*, ThermalPhoton::Table, ThermalPhoton::Table, double&, double&);

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) return 2;
    auto params = std::make_shared<ParameterReader>();
    params->readFromFile(argv[1]);
    if (argc == 5) params->phraseOneLine(argv[4]);
    params->setVal("nm", 3); params->setVal("np", 4);
    params->setVal("nphi", 8); params->setVal("nrapidity", 1);
    params->setVal("differential_flag", 0);
    std::vector<double> a,b,m,k,rt,rl,scale,coupling;
    QGP_NLO probe(params, "QGP_NLO_total");
    probe.initialize(argv[2], a,b,m,k,rt,rl);
    ThermalPhoton::Table gridT(a,b,m,k,rt), gridL(a,b,m,k,rl);
    gridT.extrapolate_momentum = params->getVal("nlo_momentum_extrapolation",0.0)==1.0;
    gridL.extrapolate_momentum = gridT.extrapolate_momentum;
    probe.RG_lookup(argv[3], coupling, scale);
    ThermalPhoton::Line couplingLine(scale,coupling);
    // Load the object's own running-coupling state through its public interface.
    probe.readEmissionrateFromFile(true);
    std::cout << std::setprecision(17);
    std::string line;
    while (std::getline(std::cin,line)) {
        std::istringstream stream(line);
        std::string mode,tag,token;
        stream >> mode >> tag;
        std::vector<double> v;
        while (stream >> token) {
            char* end=nullptr;
            const double value=std::strtod(token.c_str(),&end);
            if (end==token.c_str() || *end!='\0') return 2;
            v.push_back(value);
        }
        double x=0.,y=0.,z=0.;
        int branch=0;
        if ((mode=="rho" || mode=="raw" || mode=="direct") && v.size()==4) {
            if (mode=="direct") {
                x=gridT.interp(v[0],v[1],v[2],v[3]);
                y=gridL.interp(v[0],v[1],v[2],v[3]);
            } else {
                double input[4];
                if (mode=="rho") {
                    input[0]=std::hypot(v[2],v[3]); input[1]=v[3];
                    input[2]=v[0]; input[3]=v[1];
                } else for (int i=0;i<4;++i) input[i]=v[i];
                branch=approx_rho(input,gridT,gridL,x,y);
            }
        } else if (mode=="line" && v.size()==1) {
            x=couplingLine.interp(v[0]);
        } else if (mode=="rate" && v.size()==7) {
            const double temperature=v[4];
            probe.NLO_rate(gridT,gridL,std::hypot(v[2],v[3])*temperature,
                           v[3]*temperature,v[0],static_cast<int>(v[6]),v[1]*temperature,
                           temperature,v[5],x,y,z);
        } else return 2;
        std::cout << "POINT " << tag << " " << branch << " " << x << " " << y << " " << z << "\n";
    }
    ARSENAL::deleteA4DMatrix(gridT.F,gridT.nx,gridT.ny,gridT.nz);
    ARSENAL::deleteA4DMatrix(gridL.F,gridL.nx,gridL.ny,gridL.nz);
    delete [] couplingLine.F;
    return 0;
}
