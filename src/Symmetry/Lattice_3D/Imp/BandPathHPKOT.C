// File: Symmetry/Lattice_3D/Imp/BandPathHPKOT.C  The HPKOT port (see the interface for the reference, seekpath's MIT notice and the map).
//
// PORTED FROM seekpath (MIT; Copyright (c) 2016-2023 Giovanni Pizzi, PSI, EPFL; point coordinates by Yoyo Hinuma, Kyoto University):
//  - the extended-Bravais rules of seekpath/hpkot/__init__.py get_path (their edge-case threshold 1e-7),
//  - Table 3's conventional -> primitive matrices of seekpath/hpkot/spg_mapping.py get_P_matrix,
//  - the closed expression table of seekpath/hpkot/tools.py eval_expr / eval_expr_simple / extend_kparam (no string evaluation),
//  - the 29 cases of seekpath/hpkot/band_path_data/<case>/{k_vector_parameters,points,path}.txt, VERBATIM in kCases below,
// read 2026-12-11 from raw.githubusercontent.com/materialscloud-org/seekpath/main (lane G, with the user's approval of the source).
module qchem.Symmetry.Lattice_3D.BandPathHPKOT;
import std.compat;
import qchem.Math;

namespace qchem::Symmetry::Lattice_3D
{
namespace
{
constexpr double kEdge = 1e-7;   //!< seekpath's default threshold: a cell this close to a border between two cases is noted

//! One HPKOT case, in band_path_data's own three-file layout: "name expr" parameter lines, then "label c1 c2 c3" points, then "from to".
struct Case { const char* name; const char* params; const char* points; const char* path; };

// ---------------------------------------------------------------------------------------------------------------------------------------
// seekpath/hpkot/band_path_data, verbatim (MIT, see the file header).
// ---------------------------------------------------------------------------------------------------------------------------------------
constexpr Case kCases[] = {
{"aP2", "", R"(GAMMA 0 0 0
Z 0 0 1/2
Y 0 1/2 0
X 1/2 0 0
V 1/2 1/2 0
U 1/2 0 1/2
T 0 1/2 1/2
R 1/2 1/2 1/2)", R"(GAMMA X
Y GAMMA
GAMMA Z
R GAMMA
GAMMA T
U GAMMA
GAMMA V)"},
{"aP3", "", R"(GAMMA 0 0 0
Z 0 0 1/2
Y 0 1/2 0
Y_2 0 -1/2 0
X 1/2 0 0
V_2 1/2 -1/2 0
U_2 -1/2 0 1/2
T_2 0 -1/2 1/2
R_2 -1/2 -1/2 1/2)", R"(GAMMA X
Y GAMMA
GAMMA Z
R_2 GAMMA
GAMMA T_2
U_2 GAMMA
GAMMA V_2)"},
{"cF1", "", R"(GAMMA 0 0 0
X 1/2 0 1/2
L 1/2 1/2 1/2
W 1/2 1/4 3/4
W_2 3/4 1/4 1/2
K 3/8 3/8 3/4
U 5/8 1/4 5/8)", R"(GAMMA X
X U
K GAMMA
GAMMA L
L W
W X
X W_2)"},
{"cF2", "", R"(GAMMA 0 0 0
X 1/2 0 1/2
L 1/2 1/2 1/2
W 1/2 1/4 3/4
W_2 3/4 1/4 1/2
K 3/8 3/8 3/4
U 5/8 1/4 5/8)", R"(GAMMA X
X U
K GAMMA
GAMMA L
L W
W X)"},
{"cI1", "", R"(GAMMA 0 0 0
H 1/2 -1/2 1/2
P 1/4 1/4 1/4
N 0 0 1/2)", R"(GAMMA H
H N
N GAMMA
GAMMA P
P H
P N)"},
{"cP1", "", R"(GAMMA 0 0 0
R 1/2 1/2 1/2
M 1/2 1/2 0
X 0 1/2 0
X_1 1/2 0 0)", R"(GAMMA X
X M
M GAMMA
GAMMA R
R X
R M
M X_1)"},
{"cP2", "", R"(GAMMA 0 0 0
R 1/2 1/2 1/2
M 1/2 1/2 0
X 0 1/2 0
X_1 1/2 0 0)", R"(GAMMA X
X M
M GAMMA
GAMMA R
R X
R M)"},
{"hP1", "", R"(GAMMA 0 0 0
A 0 0 1/2
K 1/3 1/3 0
H 1/3 1/3 1/2
H_2 1/3 1/3 -1/2
M 1/2 0 0
L 1/2 0 1/2)", R"(GAMMA M
M K
K GAMMA
GAMMA A
A L
L H
H A
L M
H K
K H_2)"},
{"hP2", "", R"(GAMMA 0 0 0
A 0 0 1/2
K 1/3 1/3 0
H 1/3 1/3 1/2
H_2 1/3 1/3 -1/2
M 1/2 0 0
L 1/2 0 1/2)", R"(GAMMA M
M K
K GAMMA
GAMMA A
A L
L H
H A
L M
H K)"},
{"hR1", R"(D a*a/4/c/c
Y 5/6-2*D
N 1/3+D)", R"(GAMMA 0 0 0
T 1/2 1/2 1/2
L 1/2 0 0
L_2 0 -1/2 0
L_4 0 0 -1/2
F 1/2 0 1/2
F_2 1/2 1/2 0
S_0 N -N 0
S_2 1-N 0 N
S_4 N 0 -N
S_6 1-N N 0
H_0 1/2 -1+Y 1-Y
H_2 Y 1-Y 1/2
H_4 Y 1/2 1-Y
H_6 1/2 1-Y -1+Y
M_0 N -1+Y N
M_2 1-N 1-Y 1-N
M_4 Y N N
M_6 1-N 1-N 1-Y
M_8 N N -1+Y)", R"(GAMMA T
T H_2
H_0 L
L GAMMA
GAMMA S_0
S_2 F
F GAMMA)"},
{"hR2", R"(Z 1/6-c*c/9/a/a
H 1/2-2*Z
N 1/2+Z)", R"(GAMMA 0 0 0
T 1/2 -1/2 1/2
P_0 H -1+H H
P_2 H H H
R_0 1-H -H -H
M 1-N -N 1-N
M_2 N -1+N -1+N
L 1/2 0 0
F 1/2 -1/2 0)", R"(GAMMA L
L T
T P_0
P_2 GAMMA
GAMMA F)"},
{"mC1", R"(Z (2+a/c*cosbeta)/4/sinbeta/sinbeta
H 1/2-2*Z*c*cosbeta/a
S 3/4-b*b/4/a/a/sinbeta/sinbeta
P S-(3/4-S)*a*cosbeta/c)", R"(GAMMA 0 0 0
Y_2 -1/2 1/2 0
Y_4 1/2 -1/2 0
A 0 0 1/2
M_2 -1/2 1/2 1/2
V 1/2 0 0
V_2 0 1/2 0
L_2 0 1/2 1/2
C 1-S 1-S 0
C_2 -1+S S 0
C_4 S -1+S 0
D -1+P P 1/2
D_2 1-P 1-P 1/2
E -1+Z 1-Z 1-H
E_2 -Z Z H
E_4 Z -Z 1-H)", R"(GAMMA C
C_2 Y_2
Y_2 GAMMA
GAMMA M_2
M_2 D
D_2 A
A GAMMA
L_2 GAMMA
GAMMA V_2)"},
{"mC2", R"(Z (a*a/b/b+(1+a/c*cosbeta)/sinbeta/sinbeta)/4
M (1+a*a/b/b)/4
D -a*c*cosbeta/2/b/b
X 1/2-2*Z*c*cosbeta/a
P 1+Z-2*M
S X-2*D)", R"(GAMMA 0 0 0
Y 1/2 1/2 0
A 0 0 1/2
M 1/2 1/2 1/2
V_2 0 1/2 0
L_2 0 1/2 1/2
F -1+P 1-P 1-S
F_2 1-P P S
F_4 P 1-P 1-S
H -Z Z X
H_2 Z 1-Z 1-X
H_4 Z -Z 1-X
G -M M D
G_2 M 1-M -D
G_4 M -M -D
G_6 1-M M D)", R"(GAMMA Y
Y M
M A
A GAMMA
L_2 GAMMA
GAMMA V_2)"},
{"mC3", R"(Z (a*a/b/b+(1+a/c*cosbeta)/sinbeta/sinbeta)/4
R 1-Z*b*b/a/a
E 1/2-2*Z*c*cosbeta/a
F E/2+a*a/4/b/b+a*c*cosbeta/2/b/b
U 2*F-Z
W c/2/a/cosbeta*(1-4*U+a*a*sinbeta*sinbeta/b/b)
D -1/4+W/2-Z*c*cosbeta/a)", R"(GAMMA 0 0 0
Y 1/2 1/2 0
A 0 0 1/2
M_2 -1/2 1/2 1/2
V 1/2 0 0
V_2 0 1/2 0
L_2 0 1/2 1/2
I -1+R R 1/2
I_2 1-R 1-R 1/2
K -U U W
K_2 -1+U 1-U 1-W
K_4 1-U U W
H -Z Z E
H_2 Z 1-Z 1-E
H_4 Z -Z 1-E
N -F F D
N_2 F 1-F -D
N_4 F -F -D
N_6 1-F F D)", R"(GAMMA A
A I_2
I M_2
M_2 GAMMA
GAMMA Y
L_2 GAMMA
GAMMA V_2)"},
{"mP1", R"(Y (1+a/c*cosbeta)/2/sinbeta/sinbeta
N 1/2+Y*c*cosbeta/a)", R"(GAMMA 0 0 0
Z 0 1/2 0
B 0 0 1/2
B_2 0 0 -1/2
Y 1/2 0 0
Y_2 -1/2 0 0
C 1/2 1/2 0
C_2 -1/2 1/2 0
D 0 1/2 1/2
D_2 0 1/2 -1/2
A -1/2 0 1/2
E -1/2 1/2 1/2
H -Y 0 1-N
H_2 -1+Y 0 N
H_4 -Y 0 -N
M -Y 1/2 1-N
M_2 -1+Y 1/2 N
M_4 -Y 1/2 -N)", R"(GAMMA Z
Z D
D B
B GAMMA
GAMMA A
A E
E Z
Z C_2
C_2 Y_2
Y_2 GAMMA)"},
{"oA1", R"(X (1+b*b/c/c)/4)", R"(GAMMA 0 0 0
Y -1/2 1/2 0
T -1/2 1/2 1/2
Z 0 0 1/2
S 0 1/2 0
R 0 1/2 1/2
SIGMA_0 X X 0
C_0 -X 1-X 0
A_0 X X 1/2
E_0 -X 1-X 1/2)", R"(GAMMA Y
Y C_0
SIGMA_0 GAMMA
GAMMA Z
Z A_0
E_0 T
T Y
GAMMA S
S R
R Z
Z T)"},
{"oA2", R"(X (1+c*c/b/b)/4)", R"(GAMMA 0 0 0
Y 1/2 1/2 0
T 1/2 1/2 1/2
T_2 1/2 1/2 -1/2
Z 0 0 1/2
Z_2 0 0 -1/2
S 0 1/2 0
R 0 1/2 1/2
R_2 0 1/2 -1/2
DELTA_0 -X X 0
F_0 X 1-X 0
B_0 -X X 1/2
B_2 -X X -1/2
G_0 X 1-X 1/2
G_2 X 1-X -1/2)", R"(GAMMA Y
Y F_0
DELTA_0 GAMMA
GAMMA Z
Z B_0
G_0 T
T Y
GAMMA S
S R
R Z
Z T)"},
{"oC1", R"(X (1+a*a/b/b)/4)", R"(GAMMA 0 0 0
Y -1/2 1/2 0
T -1/2 1/2 1/2
Z 0 0 1/2
S 0 1/2 0
R 0 1/2 1/2
SIGMA_0 X X 0
C_0 -X 1-X 0
A_0 X X 1/2
E_0 -X 1-X 1/2)", R"(GAMMA Y
Y C_0
SIGMA_0 GAMMA
GAMMA Z
Z A_0
E_0 T
T Y
GAMMA S
S R
R Z
Z T)"},
{"oC2", R"(X (1+b*b/a/a)/4)", R"(GAMMA 0 0 0
Y 1/2 1/2 0
T 1/2 1/2 1/2
T_2 1/2 1/2 -1/2
Z 0 0 1/2
Z_2 0 0 -1/2
S 0 1/2 0
R 0 1/2 1/2
R_2 0 1/2 -1/2
DELTA_0 -X X 0
F_0 X 1-X 0
B_0 -X X 1/2
B_2 -X X -1/2
G_0 X 1-X 1/2
G_2 X 1-X -1/2)", R"(GAMMA Y
Y F_0
DELTA_0 GAMMA
GAMMA Z
Z B_0
G_0 T
T Y
GAMMA S
S R
R Z
Z T)"},
{"oF1", R"(J (1+a*a/b/b-a*a/c/c)/4
H (1+a*a/b/b+a*a/c/c)/4)", R"(GAMMA 0 0 0
T 1 1/2 1/2
Z 1/2 1/2 0
Y 1/2 0 1/2
SIGMA_0 0 H H
U_0 1 1-H 1-H
A_0 1/2 1/2+J J
C_0 1/2 1/2-J 1-J
L 1/2 1/2 1/2)", R"(GAMMA Y
Y T
T Z
Z GAMMA
GAMMA SIGMA_0
U_0 T
Y C_0
A_0 Z
GAMMA L)"},
{"oF2", R"(J (1+c*c/a/a-c*c/b/b)/4
K (1+c*c/a/a+c*c/b/b)/4)", R"(GAMMA 0 0 0
T 0 1/2 1/2
Z 1/2 1/2 1
Y 1/2 0 1/2
LAMBDA_0 K K 0
Q_0 1-K 1-K 1
G_0 1/2-J 1-J 1/2
H_0 1/2+J J 1/2
L 1/2 1/2 1/2)", R"(GAMMA T
T Z
Z Y
Y GAMMA
GAMMA LAMBDA_0
Q_0 Z
T G_0
H_0 Y
GAMMA L)"},
{"oF3", R"(H (1+a*a/b/b-a*a/c/c)/4
K (1+b*b/a/a-b*b/c/c)/4
P (1+c*c/b/b-c*c/a/a)/4)", R"(GAMMA 0 0 0
T 0 1/2 1/2
Z 1/2 1/2 0
Y 1/2 0 1/2
A_0 1/2 1/2+H H
C_0 1/2 1/2-H 1-H
B_0 1/2+K 1/2 K
D_0 1/2-K 1/2 1-K
G_0 P 1/2+P 1/2
H_0 1-P 1/2-P 1/2
L 1/2 1/2 1/2)", R"(GAMMA Y
Y C_0
A_0 Z
Z B_0
D_0 T
T G_0
H_0 Y
T GAMMA
GAMMA Z
GAMMA L)"},
{"oI1", R"(Z (1+a*a/c/c)/4
H (1+b*b/c/c)/4
D (b*b-a*a)/4/c/c
N (a*a+b*b)/4/c/c)", R"(GAMMA 0 0 0
X 1/2 1/2 -1/2
S 1/2 0 0
R 0 1/2 0
T 0 0 1/2
W 1/4 1/4 1/4
SIGMA_0 -Z Z Z
F_2 Z 1-Z -Z
Y_0 H -H H
U_0 1-H H -H
L_0 -N N 1/2-D
M_0 N -N 1/2+D
J_0 1/2-D 1/2+D -N)", R"(GAMMA X
X F_2
SIGMA_0 GAMMA
GAMMA Y_0
U_0 X
GAMMA R
R W
W S
S GAMMA
GAMMA T
T W)"},
{"oI2", R"(Z (1+b*b/a/a)/4
H (1+c*c/a/a)/4
D (c*c-b*b)/4/a/a
N (b*b+c*c)/4/a/a)", R"(GAMMA 0 0 0
X -1/2 1/2 1/2
S 1/2 0 0
R 0 1/2 0
T 0 0 1/2
W 1/4 1/4 1/4
Y_0 Z -Z Z
U_2 -Z Z 1-Z
LAMBDA_0 H H -H
G_2 -H 1-H H
K 1/2-D -N N
K_2 1/2+D N -N
K_4 -N 1/2-D 1/2+D)", R"(GAMMA X
X U_2
Y_0 GAMMA
GAMMA LAMBDA_0
G_2 X
GAMMA R
R W
W S
S GAMMA
GAMMA T
T W)"},
{"oI3", R"(Z (1+c*c/b/b)/4
Y (1+a*a/b/b)/4
D (a*a-c*c)/4/b/b
M (c*c+a*a)/4/b/b)", R"(GAMMA 0 0 0
X 1/2 -1/2 1/2
S 1/2 0 0
R 0 1/2 0
T 0 0 1/2
W 1/4 1/4 1/4
SIGMA_0 -Y Y Y
F_0 Y -Y 1-Y
LAMBDA_0 Z Z -Z
G_0 1-Z -Z Z
V_0 M 1/2-D -M
H_0 -M 1/2+D M
H_2 1/2+D -M 1/2-D)", R"(GAMMA X
X F_0
SIGMA_0 GAMMA
GAMMA LAMBDA_0
G_0 X
GAMMA R
R W
W S
S GAMMA
GAMMA T
T W)"},
{"oP1", "", R"(GAMMA 0 0 0
X 1/2 0 0
Z 0 0 1/2
U 1/2 0 1/2
Y 0 1/2 0
S 1/2 1/2 0
T 0 1/2 1/2
R 1/2 1/2 1/2)", R"(GAMMA X
X S
S Y
Y GAMMA
GAMMA Z
Z U
U R
R T
T Z
X U
Y T
S R)"},
{"tI1", R"(H (1+c*c/a/a)/4)", R"(GAMMA 0 0 0
M -1/2 1/2 1/2
X 0 0 1/2
P 1/4 1/4 1/4
Z H H -H
Z_0 -H 1-H H
N 0 1/2 0)", R"(GAMMA X
X M
M GAMMA
GAMMA Z
Z_0 M
X P
P N
N GAMMA)"},
{"tI2", R"(H (1+a*a/c/c)/4
Z a*a/2/c/c)", R"(GAMMA 0 0 0
M 1/2 1/2 -1/2
X 0 0 1/2
P 1/4 1/4 1/4
N 0 1/2 0
S_0 -H H H
S H 1-H -H
R -Z Z 1/2
G 1/2 1/2 -Z)", R"(GAMMA X
X P
P N
N GAMMA
GAMMA M
M S
S_0 GAMMA
X R
G M)"},
{"tP1", "", R"(GAMMA 0 0 0
Z 0 0 1/2
M 1/2 1/2 0
A 1/2 1/2 1/2
R 0 1/2 1/2
X 0 1/2 0)", R"(GAMMA X
X M
M GAMMA
GAMMA Z
Z R
R A
A Z
X R
M A)"},
};

std::vector<std::vector<std::string>> Lines(const char* text)
{
    std::vector<std::vector<std::string>> out;
    std::istringstream is(text);
    for (std::string l; std::getline(is, l);)
    {
        std::istringstream ls(l);
        std::vector<std::string> t;
        for (std::string w; ls >> w;) t.push_back(w);
        if (!t.empty()) out.push_back(t);
    }
    return out;
}

//! The conventional cell's parameters, as seekpath's get_cell_params: lengths, and the cosines of alpha (b,c), beta (a,c), gamma (a,b).
struct CellParams { double a, b, c, cosalpha, cosbeta, cosgamma; };
CellParams ParamsOf(const rvec3_t& a1, const rvec3_t& a2, const rvec3_t& a3)
{
    const double a=norm(a1), b=norm(a2), c=norm(a3);
    return {a, b, c, (a2*a3)/(b*c), (a1*a3)/(a*c), (a1*a2)/(a*b)};
}

//! seekpath's tools.eval_expr: the CLOSED table of parameter expressions (a new one is refused by name, never parsed).
double EvalParam(const std::string& e, const CellParams& p, const std::map<std::string,double>& k)
{
    const double a=p.a, b=p.b, c=p.c, cosbeta=p.cosbeta, sinbeta=std::sqrt(1.0-cosbeta*cosbeta);
    auto K=[&](const char* n){ auto it=k.find(n); if (it==k.end()) throw std::logic_error(std::string("HPKOT: parameter ")+n+" used before it is defined"); return it->second; };
    if (e=="(a*a/b/b+(1+a/c*cosbeta)/sinbeta/sinbeta)/4") return (a*a/b/b+(1.0+a/c*cosbeta)/sinbeta/sinbeta)/4.0;
    if (e=="1-Z*b*b/a/a")                         return 1.0-K("Z")*b*b/a/a;
    if (e=="1/2-2*Z*c*cosbeta/a")                 return 0.5-2.0*K("Z")*c*cosbeta/a;
    if (e=="E/2+a*a/4/b/b+a*c*cosbeta/2/b/b")     return K("E")/2.0+a*a/4.0/b/b+a*c*cosbeta/2.0/b/b;
    if (e=="2*F-Z")                               return 2.0*K("F")-K("Z");
    if (e=="c/2/a/cosbeta*(1-4*U+a*a*sinbeta*sinbeta/b/b)") return c/2.0/a/cosbeta*(1.0-4.0*K("U")+a*a*sinbeta*sinbeta/b/b);
    if (e=="-1/4+W/2-Z*c*cosbeta/a")              return -0.25+K("W")/2.0-K("Z")*c*cosbeta/a;
    if (e=="(2+a/c*cosbeta)/4/sinbeta/sinbeta")   return (2.0+a/c*cosbeta)/4.0/sinbeta/sinbeta;
    if (e=="3/4-b*b/4/a/a/sinbeta/sinbeta")       return 0.75-b*b/4.0/a/a/sinbeta/sinbeta;
    if (e=="S-(3/4-S)*a*cosbeta/c")               return K("S")-(0.75-K("S"))*a*cosbeta/c;
    if (e=="(1+a*a/b/b)/4")                       return (1.0+a*a/b/b)/4.0;
    if (e=="-a*c*cosbeta/2/b/b")                  return -a*c*cosbeta/2.0/b/b;
    if (e=="1+Z-2*M")                             return 1.0+K("Z")-2.0*K("M");
    if (e=="X-2*D")                               return K("X")-2.0*K("D");
    if (e=="(1+a/c*cosbeta)/2/sinbeta/sinbeta")   return (1.0+a/c*cosbeta)/2.0/sinbeta/sinbeta;
    if (e=="1/2+Y*c*cosbeta/a")                   return 0.5+K("Y")*c*cosbeta/a;
    if (e=="a*a/4/c/c")                           return a*a/4.0/c/c;
    if (e=="5/6-2*D")                             return 5.0/6.0-2.0*K("D");
    if (e=="1/3+D")                               return 1.0/3.0+K("D");
    if (e=="1/6-c*c/9/a/a")                       return 1.0/6.0-c*c/9.0/a/a;
    if (e=="1/2-2*Z")                             return 0.5-2.0*K("Z");
    if (e=="1/2+Z")                               return 0.5+K("Z");
    if (e=="(1+b*b/c/c)/4")                       return (1.0+b*b/c/c)/4.0;
    if (e=="(1+c*c/b/b)/4")                       return (1.0+c*c/b/b)/4.0;
    if (e=="(1+b*b/a/a)/4")                       return (1.0+b*b/a/a)/4.0;
    if (e=="(1+a*a/b/b-a*a/c/c)/4")               return (1.0+a*a/b/b-a*a/c/c)/4.0;
    if (e=="(1+a*a/b/b+a*a/c/c)/4")               return (1.0+a*a/b/b+a*a/c/c)/4.0;
    if (e=="(1+c*c/a/a-c*c/b/b)/4")               return (1.0+c*c/a/a-c*c/b/b)/4.0;
    if (e=="(1+c*c/a/a+c*c/b/b)/4")               return (1.0+c*c/a/a+c*c/b/b)/4.0;
    if (e=="(1+b*b/a/a-b*b/c/c)/4")               return (1.0+b*b/a/a-b*b/c/c)/4.0;
    if (e=="(1+c*c/b/b-c*c/a/a)/4")               return (1.0+c*c/b/b-c*c/a/a)/4.0;
    if (e=="(1+a*a/c/c)/4")                       return (1.0+a*a/c/c)/4.0;
    if (e=="(b*b-a*a)/4/c/c")                     return (b*b-a*a)/4.0/c/c;
    if (e=="(a*a+b*b)/4/c/c")                     return (a*a+b*b)/4.0/c/c;
    if (e=="(1+c*c/a/a)/4")                       return (1.0+c*c/a/a)/4.0;
    if (e=="(c*c-b*b)/4/a/a")                     return (c*c-b*b)/4.0/a/a;
    if (e=="(b*b+c*c)/4/a/a")                     return (b*b+c*c)/4.0/a/a;
    if (e=="(a*a-c*c)/4/b/b")                     return (a*a-c*c)/4.0/b/b;
    if (e=="(c*c+a*a)/4/b/b")                     return (c*c+a*a)/4.0/b/b;
    if (e=="a*a/2/c/c")                           return a*a/2.0/c/c;
    throw std::logic_error("HPKOT: an unknown parameter expression '"+e+"' (seekpath's eval_expr has no such case)");
}

//! seekpath's eval_expr_simple over extend_kparam: a constant, a parameter, or one of its forms -x, 1-x, -1+x, 1/2-x, 1/2+x.
double EvalCoord(const std::string& e, const std::map<std::string,double>& k)
{
    static constexpr std::pair<const char*, double> kConst[] = {
        {"0",0.0}, {"1/2",0.5}, {"1",1.0}, {"-1/2",-0.5}, {"1/4",0.25}, {"3/8",0.375}, {"3/4",0.75}, {"5/8",0.625}, {"1/3",1.0/3.0}};
    for (const auto& [s, v] : kConst) if (e==s) return v;
    for (const auto& [name, v] : k)
    {
        if (e==name)          return v;
        if (e=="-"+name)      return -v;
        if (e=="1-"+name)     return 1.0-v;
        if (e=="-1+"+name)    return -1.0+v;
        if (e=="1/2-"+name)   return 0.5-v;
        if (e=="1/2+"+name)   return 0.5+v;
    }
    throw std::logic_error("HPKOT: an unknown coordinate expression '"+e+"'");
}

//! HPKOT's label in display form: GAMMA -> Γ, SIGMA_0 -> Σ₀, X_1 -> X₁.
std::string Display(const std::string& l)
{
    static constexpr std::pair<const char*, const char*> kGreek[] = {{"GAMMA","Γ"}, {"SIGMA","Σ"}, {"DELTA","Δ"}, {"LAMBDA","Λ"}};
    static constexpr const char* kSub[] = {"₀","₁","₂","₃","₄","₅","₆","₇","₈","₉"};
    std::string head=l, tail;
    if (const auto u=l.find('_'); u!=std::string::npos) {head=l.substr(0,u); tail=l.substr(u+1);}
    for (const auto& [g, s] : kGreek) if (head==g) head=s;
    for (char c : tail) head += std::isdigit((unsigned char)c) ? kSub[c-'0'] : std::string(1, c);
    return head;
}

rvec3_t Column(const Matrix3D<double>& M, int j) {return rvec3_t(M(1,j), M(2,j), M(3,j));}
} // namespace

rvec3_t HPKOTPath::Point(const std::string& label) const
{
    for (size_t i=0;i<labels.size();i++) if (labels[i]==label) return points[i];
    throw std::out_of_range("HPKOTPath::Point: case "+extendedBravais+" has no point "+label);
}

Outcome<HPKOTPath, std::string> MakeHPKOTPath(const CrystalIdentity& id, const CrystalIdentifier& reducer, double tolerance)
{
    using O=Outcome<HPKOTPath, std::string>;
    std::string why;
    const StandardSetting* std_=id.RequireStandard(why);
    if (!std_) return O::Fail("no standard setting to key the HPKOT tables on: "+why);
    const StandardSetting& d=*std_;
    HPKOTPath out;
    out.spaceGroup=d.number;
    out.international=d.international;
    const int n=d.number;
    // THE BRAVAIS LATTICE (spg_mapping.get_spgroup_data): the crystal family from the number, the centring from the symbol's first letter.
    const char family = n<=2 ? 'a' : n<=15 ? 'm' : n<=74 ? 'o' : n<=142 ? 't' : n<=194 ? 'h' : 'c';
    out.bravais=std::string(1, family)+d.centring;
    Matrix3D<double> L=d.conventional;   // the conventional cell, columns
    CellParams p=ParamsOf(Column(L,1), Column(L,2), Column(L,3));
    const double a=p.a, b=p.b, c=p.c;
    auto note=[&](const std::string& s){ out.notes.push_back(s); };
    std::string ext;
    const std::string& bl=out.bravais;
    // Q: the conventional -> HPKOT primitive matrix, (a_p b_p c_p) = (a_s b_s c_s) Q (Table 3; the Niggli cell's for aP)
    Matrix3D<double> Q(1,0,0, 0,1,0, 0,0,1);
    if (bl=="cP")      ext = n<=206 ? "cP1" : "cP2";
    else if (bl=="cF") ext = n<=206 ? "cF1" : "cF2";
    else if (bl=="cI") ext = "cI1";
    else if (bl=="tP") ext = "tP1";
    else if (bl=="tI")
    {
        if (std::abs(c-a)<kEdge) note("tI lattice, but a almost equal to c");
        ext = c<=a ? "tI1" : "tI2";
    }
    else if (bl=="oP") ext = "oP1";
    else if (bl=="oF")
    {
        if (std::abs(1/(a*a)-(1/(b*b)+1/(c*c)))<kEdge) note("oF lattice, but 1/a^2 almost equal to 1/b^2 + 1/c^2");
        if (std::abs(1/(c*c)-(1/(a*a)+1/(b*b)))<kEdge) note("oF lattice, but 1/c^2 almost equal to 1/a^2 + 1/b^2");
        ext = 1/(a*a) > 1/(b*b)+1/(c*c) ? "oF1" : 1/(c*c) > 1/(a*a)+1/(b*b) ? "oF2" : "oF3";
    }
    else if (bl=="oI")
    {
        // the longest vector picks the case: c -> oI1, a -> oI2, b -> oI3 (seekpath sorts (length, case, name) descending)
        std::array<std::tuple<double,int,char>,3> v{std::tuple{c,1,'c'}, std::tuple{b,3,'b'}, std::tuple{a,2,'a'}};
        std::sort(v.begin(), v.end());
        std::reverse(v.begin(), v.end());
        if (std::abs(std::get<0>(v[0])-std::get<0>(v[1]))<kEdge)
            note(std::string("oI lattice, but the two longest vectors ")+std::get<2>(v[0])+" and "+std::get<2>(v[1])+" have almost the same length");
        ext = "oI"+std::to_string(std::get<1>(v[0]));
    }
    else if (bl=="oC")
    {
        if (std::abs(b-a)<kEdge) note("oC lattice, but a almost equal to b");
        ext = a<=b ? "oC1" : "oC2";
    }
    else if (bl=="oA")
    {
        if (std::abs(b-c)<kEdge) note("oA lattice, but b almost equal to c");
        ext = b<=c ? "oA1" : "oA2";
    }
    else if (bl=="hP")
    {
        static constexpr int kHP1[] = {143,144,145,146,147,148,149,151,153,157,159,160,161,162,163};
        ext = std::find(std::begin(kHP1), std::end(kHP1), n)!=std::end(kHP1) ? "hP1" : "hP2";
    }
    else if (bl=="hR")
    {
        if (std::abs(std::sqrt(3.0)*a-std::sqrt(2.0)*c)<kEdge) note("hR lattice, but sqrt(3)a almost equal to sqrt(2)c");
        ext = std::sqrt(3.0)*a <= std::sqrt(2.0)*c ? "hR1" : "hR2";
    }
    else if (bl=="mP") ext = "mP1";
    else if (bl=="mC")
    {
        const double sb2=1.0-p.cosbeta*p.cosbeta;
        if (std::abs(b-a*std::sqrt(sb2))<kEdge) note("mC lattice, but b almost equal to a*sin(beta)");
        if (b < a*std::sqrt(sb2)) ext = "mC1";
        else
        {
            const double t=-a*p.cosbeta/c+a*a*sb2/(b*b);
            if (std::abs(t-1.0)<kEdge) note("mC lattice, but -a*cos(beta)/c + a^2*sin(beta)^2/b^2 almost equal to 1");
            ext = t<=1.0 ? "mC2" : "mC3";
        }
    }
    else if (bl=="aP")
    {
        // The cell Niggli-reduced IN RECIPROCAL SPACE, then the HPKOT M2 / M3 changes of basis to all-acute (aP3) or all-obtuse (aP2).
        auto recip=[](const Matrix3D<double>& M){ return Matrix3D<double>(Transpose(Invert(M))); };   // b_j columns, without 2 pi
        auto reduced=reducer.NiggliReduce(recip(L), tolerance);
        if (!reduced) return O::Fail("the triclinic cell's reciprocal Niggli reduction: "+reduced.Error().details);
        const Matrix3D<double> R2=*reduced;
        auto kparams=[&](const Matrix3D<double>& Rec){ return ParamsOf(Column(Rec,1), Column(Rec,2), Column(Rec,3)); };
        const CellParams k2=kparams(R2);
        const double cond[3]={std::abs(k2.b*k2.c*k2.cosalpha), std::abs(k2.c*k2.a*k2.cosbeta), std::abs(k2.a*k2.b*k2.cosgamma)};
        const int smallest=int(std::min_element(cond, cond+3)-cond);
        // seekpath's M2 (applied to the REAL cell's column matrix): [[0,0,1],[1,0,0],[0,1,0]], [[0,1,0],[0,0,1],[1,0,0]], identity
        const Matrix3D<double> M2s[3]={Matrix3D<double>(0,0,1, 1,0,0, 0,1,0), Matrix3D<double>(0,1,0, 0,0,1, 1,0,0), Matrix3D<double>(1,0,0, 0,1,0, 0,0,1)};
        const Matrix3D<double> real2=recip(R2);
        const Matrix3D<double> real3=real2*M2s[smallest];
        const CellParams k3=kparams(recip(real3));
        if (std::abs(k3.cosalpha)<kEdge) note("aP lattice, but the k_alpha3 angle is almost equal to 90 degrees");
        if (std::abs(k3.cosbeta)<kEdge)  note("aP lattice, but the k_beta3 angle is almost equal to 90 degrees");
        if (std::abs(k3.cosgamma)<kEdge) note("aP lattice, but the k_gamma3 angle is almost equal to 90 degrees");
        const bool A_=k3.cosalpha>0.0, B_=k3.cosbeta>0.0, C_=k3.cosgamma>0.0;
        Matrix3D<double> M3(1,0,0, 0,1,0, 0,0,1);
        if      ( A_ &&  B_ &&  C_) {}                                    // 1a
        else if (!A_ && !B_ && !C_) {}                                    // 1b
        else if ( A_ && !B_ && !C_) M3=Matrix3D<double>(1,0,0, 0,-1,0, 0,0,-1);    // 2a
        else if (!A_ &&  B_ &&  C_) M3=Matrix3D<double>(1,0,0, 0,-1,0, 0,0,-1);    // 2b
        else if (!A_ &&  B_ && !C_) M3=Matrix3D<double>(-1,0,0, 0,1,0, 0,0,-1);    // 3a
        else if ( A_ && !B_ &&  C_) M3=Matrix3D<double>(-1,0,0, 0,1,0, 0,0,-1);    // 3b
        else if (!A_ && !B_ &&  C_) M3=Matrix3D<double>(-1,0,0, 0,-1,0, 0,0,1);    // 4a
        else                        M3=Matrix3D<double>(-1,0,0, 0,-1,0, 0,0,1);    // 4b
        const Matrix3D<double> realF=real3*M3;
        const CellParams kf=kparams(recip(realF));
        if      (kf.cosalpha<=0.0 && kf.cosbeta<=0.0 && kf.cosgamma<=0.0) ext="aP2";   // all-obtuse
        else if (kf.cosalpha>=0.0 && kf.cosbeta>=0.0 && kf.cosgamma>=0.0) ext="aP3";   // all-acute
        else return O::Fail("HPKOT: a triclinic cell neither all-obtuse nor all-acute after the M3 change of basis");
        // Q = L^{-1} realF, an integer matrix: the reduced cell in the conventional one's basis
        Q=Invert(L)*realF;
        for (int i=1;i<=3;i++) for (int j=1;j<=3;j++)
        {
            const double r0=std::round(Q(i,j));
            if (std::abs(Q(i,j)-r0)>1e-6) return O::Fail("HPKOT: the Niggli-reduced triclinic cell is not a lattice basis of the conventional one");
            Q(i,j)=r0;
        }
        L=realF;
        p=ParamsOf(Column(L,1), Column(L,2), Column(L,3));
    }
    else return O::Fail("HPKOT: an unknown Bravais lattice '"+bl+"' for space group "+std::to_string(n));
    out.extendedBravais=ext;
    if (bl!="aP")   // Table 3 (spg_mapping.get_P_matrix): (a_p b_p c_p) = (a b c) P
    {
        const double h=0.5, t=1.0/3.0;
        if (bl=="cF" || bl=="oF")                    Q=Matrix3D<double>(0,h,h, h,0,h, h,h,0);
        else if (bl=="cI" || bl=="tI" || bl=="oI")   Q=Matrix3D<double>(-h,h,h, h,-h,h, h,h,-h);
        else if (bl=="hR")                           Q=Matrix3D<double>(2*t,-t,-t, t,t,-2*t, t,t,t);
        else if (bl=="oC")                           Q=Matrix3D<double>(h,h,0, -h,h,0, 0,0,1);
        else if (bl=="oA")                           Q=Matrix3D<double>(0,0,1, h,h,0, -h,h,0);
        else if (bl=="mC")                           Q=Matrix3D<double>(h,-h,0, h,h,0, 0,0,1);
    }
    // THE CASE'S POINTS, in HPKOT's primitive reciprocal basis, then mapped: k = (Q^{-1} P)^T k_p (the interface's derivation).
    const Case* cs=nullptr;
    for (const Case& k : kCases) if (ext==k.name) cs=&k;
    if (!cs) return O::Fail("HPKOT: no table for case "+ext);
    std::map<std::string,double> kparam;
    for (const auto& t : Lines(cs->params))
    {
        if (t.size()!=2) throw std::logic_error("HPKOT: a malformed parameter line in case "+ext);
        kparam[t[0]]=EvalParam(t[1], p, kparam);
    }
    const Matrix3D<double> P=d.transformation;
    const Matrix3D<double> map=Transpose(Invert(Q)*P);
    for (const auto& t : Lines(cs->points))
    {
        if (t.size()!=4) throw std::logic_error("HPKOT: a malformed point line in case "+ext);
        const rvec3_t kp(EvalCoord(t[1], kparam), EvalCoord(t[2], kparam), EvalCoord(t[3], kparam));
        out.labels.push_back(Display(t[0]));
        out.points.push_back(map*kp);
    }
    for (const auto& t : Lines(cs->path))
    {
        if (t.size()!=2) throw std::logic_error("HPKOT: a malformed path line in case "+ext);
        out.segments.push_back({Display(t[0]), Display(t[1])});
    }
    return O::Ok(std::move(out));
}

} // namespace qchem::Symmetry::Lattice_3D
