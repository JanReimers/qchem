// cmake/Dftd3Smoke.cpp -- simple-dftd3 (Grimme's D3 dispersion, LGPL-3.0-or-later) through its C API: the dependency check.
//
// OpenWork §2 D3 row (user ruling 2026-12-02: "I suggest we start by linking simple-dftd3 and then decide about re-implementing
// ourselves later").  The D3(BJ) Hamiltonian term is lane A's; this file only proves the LINK and pins the CONVENTIONS it will rely on.
//
//   Dftd3Smoke              configure's smoke (cmake/Dependencies.cmake try_run): the library loads, its version is the pin's, and a
//                           PBE D3(BJ) energy of a small periodic cell comes back finite and negative.
//   Dftd3Smoke <s-dftd3>    ctest Dftd3Smoke.CApiMatchesItsCLIAndItsDerivatives: on a symmetry-broken CoO2 O1 cell (3 atoms, lane H's
//                           battery cathode), with and without the ATM three-body term,
//                             (1) energy, gradient and virial from the C API equal the library's own CLI (JSON) on the same input;
//                             (2) the gradient is the central finite difference of the energy in each Cartesian coordinate;
//                             (3) the virial is the central finite difference of the energy in each symmetric strain
//                           (with ATM, (2) and (3) sample a few components: its three-body sum is the slow part).
//
// THE CONVENTIONS (what (2) and (3) establish, for the term that calls this):
//   * lengths in BOHR, energies in HARTREE, in and out; atoms by atomic number;
//   * positions[natoms][3] Cartesian; lattice[3][3] holds one LATTICE VECTOR PER ROW;
//   * gradient[natoms][3] = dE/dR (the force is minus this);
//   * sigma[3][3] = dE/dε, the energy's derivative in the symmetric strain ε (positions and lattice both deformed, r -> (1+ε) r),
//     in Hartree, NOT divided by the volume: the stress is sigma / V.  It is symmetric.
//
// Standalone on purpose (std only, nlohmann/json to read the CLI's dump): no qchem module, so it can run at configure time.
#include "dftd3.h"
#include <nlohmann/json.hpp>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <unistd.h>   // getpid: a private scratch directory per run

namespace
{
using Mat3=std::array<std::array<double,3>,3>;

struct Cell
{
    std::vector<int> Z;
    std::vector<double> r;   // [natoms][3], bohr
    Mat3 lattice;            // one lattice vector per row, bohr
};

// CoO2 in the O1 stacking (lane H's QE relax: a 2.826 Å, c 4.921 Å; OpenWork §2 D3 row), O at ±(1/3, 2/3, z), with Co pushed off its
// site so that no gradient or virial component vanishes by symmetry.
Cell CoO2()
{
    const double bohr=0.529177210903, a=2.826/bohr, c=4.921/bohr, z=0.23;
    Cell cell;
    cell.lattice={{{a,0,0},{-a/2,a*std::sqrt(3.0)/2,0},{0,0,c}}};
    const double frac[3][3]={{0.0,0.0,0.0},{1.0/3,2.0/3,z},{2.0/3,1.0/3,-z}};
    cell.Z={27,8,8};
    for (int n=0;n<3;n++)
        for (int i=0;i<3;i++)
            cell.r.push_back(frac[n][0]*cell.lattice[0][i]+frac[n][1]*cell.lattice[1][i]+frac[n][2]*cell.lattice[2][i]);
    cell.r[0]+=0.05; cell.r[1]+=0.02; cell.r[2]+=0.01;
    return cell;
}

struct Result
{
    double E=0;
    std::vector<double> g;   // [natoms][3]
    Mat3 sigma{};
};

[[noreturn]] void Fail(const std::string& why)
{
    std::fprintf(stderr,"Dftd3Smoke: FAILED -- %s\n",why.c_str());
    std::exit(1);
}

void Check(dftd3_error error, const char* where)
{
    if (!dftd3_check_error(error)) return;
    char msg[512];
    dftd3_get_error(error,msg,nullptr);
    Fail(std::string(where)+": "+msg);
}

Result Evaluate(const Cell& cell, bool atm)
{
    dftd3_error error=dftd3_new_error();
    const bool periodic[3]={true,true,true};
    const int natoms=static_cast<int>(cell.Z.size());
    dftd3_structure mol=dftd3_new_structure(error,natoms,cell.Z.data(),cell.r.data(),&cell.lattice[0][0],periodic);
    Check(error,"dftd3_new_structure");
    dftd3_model model=dftd3_new_d3_model(error,mol);
    Check(error,"dftd3_new_d3_model");
    char method[]="pbe";
    dftd3_param param=dftd3_load_rational_damping(error,method,atm);
    Check(error,"dftd3_load_rational_damping");
    Result res;
    res.g.resize(3*natoms);
    dftd3_get_dispersion(error,mol,model,param,&res.E,res.g.data(),&res.sigma[0][0]);
    Check(error,"dftd3_get_dispersion");
    dftd3_delete_param(&param);
    dftd3_delete_model(&model);
    dftd3_delete_structure(&mol);
    dftd3_delete_error(&error);
    return res;
}

double EnergyStrained(const Cell& cell, bool atm, int i, int j, double e)
{
    Mat3 F{};   // the symmetric strain: F = 1 + ε, ε_ij = ε_ji = e/2 off the diagonal, e on it
    for (int k=0;k<3;k++) F[k][k]=1;
    F[i][j]+=(i==j ? e : e/2);
    if (i!=j) F[j][i]+=e/2;
    Cell s=cell;
    for (size_t n=0;n<cell.Z.size();n++)
        for (int k=0;k<3;k++)
        {
            s.r[3*n+k]=0;
            for (int l=0;l<3;l++) s.r[3*n+k]+=F[k][l]*cell.r[3*n+l];
        }
    for (int v=0;v<3;v++)
        for (int k=0;k<3;k++)
        {
            s.lattice[v][k]=0;
            for (int l=0;l<3;l++) s.lattice[v][k]+=F[k][l]*cell.lattice[v][l];
        }
    return Evaluate(s,atm).E;
}

void Compare(const char* what, double got, double want, double tol, double& worst)
{
    const double d=std::abs(got-want);
    worst=std::max(worst,d);
    if (d>tol) Fail(std::string(what)+": "+std::to_string(got)+" against "+std::to_string(want)+" (|Δ| "+std::to_string(d)+" > "+std::to_string(tol)+")");
}

// The same cell for the CLI, as a Turbomole coord file in bohr: no unit conversion stands between the two routes.
void WriteCoord(const Cell& cell, const std::filesystem::path& file)
{
    const char* symbol[]={"","h","he","li","be","b","c","n","o","f","ne","na","mg","al","si","p","s","cl","ar","k","ca","sc","ti","v","cr","mn","fe","co"};
    std::FILE* f=std::fopen(file.c_str(),"w");
    if (!f) Fail("cannot write "+file.string());
    std::fprintf(f,"$coord\n");
    for (size_t n=0;n<cell.Z.size();n++)
        std::fprintf(f,"%.17g %.17g %.17g %s\n",cell.r[3*n],cell.r[3*n+1],cell.r[3*n+2],symbol[cell.Z[n]]);
    std::fprintf(f,"$periodic 3\n$lattice bohr\n");
    for (int v=0;v<3;v++) std::fprintf(f,"%.17g %.17g %.17g\n",cell.lattice[v][0],cell.lattice[v][1],cell.lattice[v][2]);
    std::fprintf(f,"$end\n");
    std::fclose(f);
}

Result RunCLI(const std::string& cli, const Cell& cell, bool atm, const std::filesystem::path& dir)
{
    WriteCoord(cell,dir/"coord");
    const std::string cmd="cd '"+dir.string()+"' && '"+cli+"' run -i coord --bj pbe"+(atm ? " --atm" : "")+
                          " --noedisp --grad dftd3.txt --json out.json coord > cli.log 2>&1";
    if (std::system(cmd.c_str())!=0) Fail("the CLI failed: "+cmd+" (see "+(dir/"cli.log").string()+")");
    std::ifstream in(dir/"out.json");
    const nlohmann::json j=nlohmann::json::parse(in);
    Result res;
    res.E=j.at("energy").get<double>();
    res.g=j.at("gradient").get<std::vector<double>>();
    const auto v=j.at("virial").get<std::vector<double>>();
    for (int i=0;i<3;i++)
        for (int k=0;k<3;k++) res.sigma[i][k]=v[3*i+k];
    return res;
}
} // namespace

int main(int argc, char** argv)
{
    const Cell cell=CoO2();
    if (argc<2)
    {
        const Result r=Evaluate(cell,false);
        if (!std::isfinite(r.E) || r.E>=0) Fail("the PBE D3(BJ) energy of CoO2 is "+std::to_string(r.E)+" Ha (want finite, negative)");
        std::printf("%d %.10f\n",dftd3_get_version(),r.E);
        return 0;
    }
    const std::string cli=argv[1];
    const auto dir=std::filesystem::temp_directory_path()/("Dftd3Smoke-"+std::to_string(::getpid()));
    std::filesystem::create_directories(dir);
    for (bool atm : {false,true})
    {
        const char* tag=atm ? "D3(BJ)+ATM" : "D3(BJ)";
        const Result api=Evaluate(cell,atm), ref=RunCLI(cli,cell,atm,dir);
        double worstCLI=0, worstG=0, worstS=0;
        // (1) the C API against the CLI: the same library on the same bits, so only roundoff may differ.
        Compare("E vs CLI",api.E,ref.E,1e-13,worstCLI);
        for (size_t k=0;k<api.g.size();k++) Compare("gradient vs CLI",api.g[k],ref.g[k],1e-13,worstCLI);
        for (int i=0;i<3;i++)
            for (int k=0;k<3;k++) Compare("virial vs CLI",api.sigma[i][k],ref.sigma[i][k],1e-13,worstCLI);
        // The ATM term costs ~0.5 s an evaluation (two-body: ms), so with it the differences SAMPLE: one coordinate per atom, each in
        // a different direction, and one diagonal and one off-diagonal strain; without it they cover every component.
        auto sampled=[atm](size_t k) { return !atm || k%4==0; };                 // coordinates 0, 4, 8: x of atom 1, y of 2, z of 3
        auto sampledStrain=[atm](int i, int k) { return !atm || (i==2 && k==2) || (i==0 && k==1); };
        // (2) dE/dR by central differences, h = 1e-4 bohr: measured within 1.3e-12 Ha/bohr of the analytic gradient on this cell.
        const double h=1e-4;
        for (size_t k=0;k<api.g.size();k++)
        {
            if (!sampled(k)) continue;
            Cell p=cell, m=cell;
            p.r[k]+=h; m.r[k]-=h;
            Compare("gradient vs FD",api.g[k],(Evaluate(p,atm).E-Evaluate(m,atm).E)/(2*h),1e-9,worstG);
        }
        // (3) dE/dε by central differences in each symmetric strain, e = 1e-5: measured within 1.6e-11 Ha.
        const double e=1e-5;
        for (int i=0;i<3;i++)
            for (int k=0;k<3;k++)
                if (sampledStrain(i,k)) Compare("virial vs strain FD",api.sigma[i][k],(EnergyStrained(cell,atm,i,k,e)-EnergyStrained(cell,atm,i,k,-e))/(2*e),1e-9,worstS);
        std::printf("%s  E %.12f Ha;  |Δ| vs CLI %.1e;  gradient vs FD %.1e Ha/bohr;  virial vs strain FD %.1e Ha\n",
                    tag,api.E,worstCLI,worstG,worstS);
    }
    std::filesystem::remove_all(dir);
    std::printf("simple-dftd3 %d: the C API matches its CLI and its own derivatives\n",dftd3_get_version());
    return 0;
}
