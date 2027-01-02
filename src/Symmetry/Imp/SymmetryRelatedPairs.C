// File: Symmetry/Imp/SymmetryRelatedPairs.C  Where each operation takes each function, the stars of pairs that follow from it, and the matrices over them.
module qchem.Symmetry.SymmetryRelatedPairs;
import std.compat;
import qchem.Symmetry.Lattice_3D.BlochOperationRep;   // ImageOfK
import qchem.Constants;   // π
import qchem.Matrix3D;
import qchem.Blaze;
import qchem.NanMax;

namespace qchem::Symmetry
{
namespace
{
constexpr double kSame=1e-9;   // of two phases, two k points, or a matrix element and 1

ivec3_t Apply(const rmat3_t& W, const ivec3_t& n)   // W is a whole-number matrix up to rounding
{
    const rvec3_t r=W*rvec3_t(n.x, n.y, n.z);
    return ivec3_t(int(std::lround(r.x)), int(std::lround(r.y)), int(std::lround(r.z)));
}
bool KeepsK(const SymOp& op, const rvec3_t& k)
{
    const rvec3_t d=Lattice_3D::ImageOfK(op, k)-k;
    return std::ranges::all_of(std::array{d.x,d.y,d.z}, [](double x) {return std::fabs(x-std::round(x))<=kSame;});
}
} //anon

SymmetryRelatedPairs::SymmetryRelatedPairs(const std::vector<SymOp>& ops, const rmat3_t& A, const SeedList& functions, const rvec3_t& k, double tol)
    : itsNumFunctions(functions.NumFunctions())
{
    if (!(tol>0.0)) throw std::invalid_argument("SymmetryRelatedPairs: the tolerance must be positive");
    itsKey=std::format("k {} {} {}", k.x, k.y, k.z);
    for (const SymOp& op : ops)
    {
        if (op.sigma!=SpinAction::None || !KeepsK(op, k)) continue;
        auto move=MoveOf(op, A, functions, tol);
        if (!move) continue;
        itsMoves.push_back(std::move(*move));
        for (int i=0;i<3;i++) itsKey+=std::format(";{} {} {}", op.W(i,0), op.W(i,1), op.W(i,2));
        itsKey+=std::format("|{} {} {}", op.tau.x, op.tau.y, op.tau.z);
    }
    SortPairs(k, tol);
}

std::optional<SymmetryRelatedPairs::Move> SymmetryRelatedPairs::MoveOf(const SymOp& op, const rmat3_t& A, const SeedList& functions, double tol) const
{
    const rmat3_t Ainv=Invert(A), R=A*op.W*Ainv;
    Move m{.W=op.W, .to=std::vector<size_t>(itsNumFunctions), .sign=std::vector<int>(itsNumFunctions), .cell=std::vector<ivec3_t>(itsNumFunctions)};
    for (size_t s=0;s<functions.NumSeeds();s++)
    {
        const AnalyticSeed& from=functions[s];
        const rvec3_t image=op.W*(Ainv*from.Centre())+op.tau;
        size_t  t=0;
        ivec3_t cell;
        for (;t<functions.NumSeeds();t++)
        {
            if (functions[t].Kind()!=from.Kind()) continue;
            const rvec3_t d=image-Ainv*functions[t].Centre();
            cell=ivec3_t(int(std::lround(d.x)), int(std::lround(d.y)), int(std::lround(d.z)));
            const rvec3_t miss=A*(d-rvec3_t(cell.x, cell.y, cell.z));
            if (miss*miss<=tol*tol) break;
        }
        if (t==functions.NumSeeds()) return std::nullopt;
        const rmat_t  D=from.Angular().Rep(R);
        const rvec_t& N=from.Norms();
        const rvec_t& Nt=functions[t].Norms();
        for (size_t a=0;a<D.columns();a++)
        {
            size_t b=0;
            for (size_t c=1;c<D.rows();c++) if (std::fabs(D(c,a))>std::fabs(D(b,a))) b=c;
            for (size_t c=0;c<D.rows();c++) if (std::fabs(std::fabs(D(c,a)*N[a]/Nt[c])-(c==b ? 1.0 : 0.0))>kSame) return std::nullopt;   // it mixes them
            const size_t i=functions.First(s)+a;
            m.to[i]=functions.First(t)+b; m.sign[i]= D(b,a)>0 ? 1 : -1; m.cell[i]=cell;
        }
    }
    return m;
}

// The operations are a group, so one application of each to the first pair of a star gives the whole star.  An operation takes the pair (i,j), j in cell n, to (i',j') with j' in cell
// Wn+d, d the cell of j' less that of i'; and M(i',j') = zeta M(i,j), with zeta the two signs times exp(2 pi i k.d).
//
// Does the star vanish?  The operations that keep the first pair say it all: two that take it to one other pair with different factors differ by one that keeps it, with a factor that is not 1.
void SymmetryRelatedPairs::SortPairs(const rvec3_t& k, double tol)
{
    const size_t nn=itsNumFunctions, none=nn*nn;
    const bool   real= k.x==0.0 && k.y==0.0 && k.z==0.0;
    itsPairs.assign(nn*nn, Pair{.first=none});
    itsShifts.assign(nn*nn, {});
    for (size_t i=0;i<nn;i++) for (size_t j=i;j<nn;j++)
    {
        const size_t s0=Slot(i,j);
        if (itsPairs[s0].first!=none) continue;
        itsPairs[s0].first=s0;
        std::vector<size_t> star{s0};
        std::vector<Shift>& shifts=itsShifts[s0];
        bool   vanishes=false;
        size_t keep=0;   // operations that take the first pair to itself
        for (const Move& m : itsMoves)
        {
            size_t        x=m.to[i], y=m.to[j];
            const int     sign=m.sign[i]*m.sign[j];
            const ivec3_t d=m.cell[j]-m.cell[i];
            const dcmplx  zeta= real ? dcmplx(sign) : double(sign)*std::polar(1.0, 2.0*π*(k.x*d.x+k.y*d.y+k.z*d.z));
            const bool    exchanged= x>y;
            if (exchanged) std::swap(x,y);
            const size_t  s1=Slot(x,y);
            Pair&         p=itsPairs[s1];
            if (s1==s0)
            {
                keep++;
                // Back to itself: M = zeta M, so a zeta that is not 1 leaves only M = 0.  With the exchange conj(M) = zeta M.  That fixes the phase of M, and is
                // not used; but at k=0 M is real, and it says the same as without.
                if (exchanged && !real) continue;
                if (std::abs(zeta-1.0)>kSame) vanishes=true;
                else                          shifts.push_back({m.W, d, exchanged});
            }
            else if (p.first==none)
            {
                p={.first=s0, .factor=zeta, .exchanged=exchanged};
                star.push_back(s1);
            }
        }
        if (star.size()*keep!=itsMoves.size())   // for a group the product is its order
            throw std::invalid_argument(std::format("SymmetryRelatedPairs: the {} operations that take every function to within {} bohr of one like it are not a group: the centres are "
                                                    "symmetric only to about that distance, and another tolerance is needed", itsMoves.size(), tol));
        if (i==j)   // the product with j in cell n is the one with j in cell -n, seen from there
        {
            const size_t n=shifts.size();
            for (size_t e=0;e<n;e++) {Shift t=shifts[e]; t.reversed=!t.reversed; shifts.push_back(t);}
        }
        for (const size_t s : star) {itsPairs[s].starSize=star.size(); itsPairs[s].vanishes=vanishes;}
    }
}

std::vector<ivec3_t> SymmetryRelatedPairs::CellsLike(size_t i, size_t j, const ivec3_t& n) const
{
    std::vector<ivec3_t> cells{n};
    for (const Shift& s : itsShifts[Slot(i,j)])
    {
        ivec3_t image=Apply(s.W, n)+s.d;
        if (s.reversed) image=ivec3_t(-image.x, -image.y, -image.z);
        if (!std::ranges::contains(cells, image)) cells.push_back(image);
    }
    return cells;
}

void SymmetryRelatedPairs::Require(size_t n, const char* who) const
{
    if (n!=itsNumFunctions)
        throw std::invalid_argument(std::string("SymmetryRelatedPairs::")+who+": a matrix over "+std::to_string(n)+" functions, and the pairs are of "+std::to_string(itsNumFunctions));
}

chmat_t SymmetryRelatedPairs::Average(const chmat_t& D) const
{
    Require(D.rows(), "Average");
    const size_t nn=itsNumFunctions;
    std::vector<dcmplx> sum(nn*nn, dcmplx(0.0));   // at the first pair of each star
    for (size_t i=0;i<nn;i++) for (size_t j=i;j<nn;j++)
    {
        const Pair& p=At(i,j);
        if (p.vanishes) continue;
        const dcmplx d(D(i,j));
        sum[p.first]+=std::conj(p.factor)*(p.exchanged ? std::conj(d) : d);
    }
    chmat_t mean(nn);
    for (size_t i=0;i<nn;i++) for (size_t j=i;j<nn;j++)
        if (Represents(i,j))
        {
            const dcmplx m=sum[Slot(i,j)]/double(StarSize(i,j));
            mean(i,j)= i==j ? dcmplx(std::real(m)) : m;
        }
    Complete(mean);
    return mean;
}

void SymmetryRelatedPairs::Complete(chmat_t& M) const
{
    Require(M.rows(), "Complete");
    const size_t nn=itsNumFunctions;
    for (size_t i=0;i<nn;i++) for (size_t j=i;j<nn;j++)
    {
        const Pair& p=At(i,j);
        if (p.vanishes) {M(i,j)=dcmplx(0.0); continue;}
        if (p.first==Slot(i,j)) continue;
        dcmplx v=p.factor*dcmplx(M(p.first/nn, p.first%nn));
        if (p.exchanged) v=std::conj(v);
        M(i,j)= i==j ? dcmplx(std::real(v)) : v;
    }
}

rsmat_t SymmetryRelatedPairs::Largest(const chmat_t& M) const
{
    Require(M.rows(), "Largest");
    const size_t nn=itsNumFunctions;
    std::vector<double> largest(nn*nn, 0.0);
    for (size_t i=0;i<nn;i++) for (size_t j=i;j<nn;j++)
        if (const Pair& p=At(i,j); !p.vanishes) largest[p.first]=NanMax(largest[p.first], std::abs(dcmplx(M(i,j))));
    rsmat_t L(nn);
    for (size_t i=0;i<nn;i++) for (size_t j=i;j<nn;j++) L(i,j)=largest[At(i,j).first];
    return L;
}

} //namespace
