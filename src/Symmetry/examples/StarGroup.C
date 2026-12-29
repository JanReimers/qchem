// A quantity on the points G of reciprocal space, computed once per star.
import std;
import qchem.Symmetry.StarGroup;
import qchem.Types;
using namespace qchem;

int main()
{
    // The four quarter turns about c.
    std::vector<Symmetry::SymOp> turns;
    Matrix3D<double> W(1,0,0, 0,1,0, 0,0,1);
    const Matrix3D<double> quarter(0,-1,0, 1,0,0, 0,0,1);
    for (int i=0; i<4; i++) {turns.push_back({W, {0,0,0}}); W = quarter*W;}
    const Symmetry::StarGroup group(turns);

    std::vector<ivec3_t> G;                                       // 25 points of a square
    for (int x=-2; x<=2; x++) for (int y=-2; y<=2; y++) G.push_back({x, y, 0});

    std::size_t calls = 0;
    const auto kernel = [](const ivec3_t& g) {return dcmplx(1.0/(1+g.x*g.x+g.y*g.y));};
    const auto values = group.EvaluateOnGStars(G, kernel, &calls);
    std::println("{} points, {} stars, {} evaluations", G.size(), group.CountGStars(G), calls);

    for (std::size_t i=0; i<G.size(); i++) if (std::abs(values[i]-kernel(G[i]))>1e-14) return 1;
    return calls==7 ? 0 : 1;                                      // the centre, and 24 points in stars of four
}
