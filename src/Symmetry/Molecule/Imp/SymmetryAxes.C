// File: Symmetry/Molecule/Imp/SymmetryAxes.C  The axes from the operations, then from the atoms.
module qchem.Symmetry.Molecule.SymmetryAxes;
import std.compat;
import qchem.Vector3D;   // norm, Cross
import qchem.Symmetry.Molecule.Internal.PointGroup;   // SymPoint, Centroid

namespace qchem::Symmetry::Molecule
{

namespace
{
using AxesOrWhy=Outcome<Matrix3D<double>,std::string>;

//! Why \a op is no operation of a molecule about a held centre; empty when it is one.
std::string WhyNotPointOperation(const SymOp& op)
{
    if (norm(op.tau)>0.0) return "has a translation; it must act about the centre of the atoms, {W | 0}";
    if (op.sigma!=SpinAction::None) return "acts on the spin, which is not built for a molecule";
    const Matrix3D<double> P=Transpose(op.W)*op.W;
    for (int i=0; i<3; i++) for (int j=0; j<3; j++) if (!(std::abs(P(i,j)-(i==j ? 1.0 : 0.0))<=1e-10)) return "is no rotation or reflection";
    return {};
}

//! \brief The axes from the operations alone.  Each operation W != E is its own inverse, so (I+W)/2 and (I-W)/2 project onto what it keeps and what it reverses; one of them
//! that keeps a single direction names an AXIS (a two-fold axis, the normal of a mirror).  Where the operations leave a choice, x, y and z are kept.
AxesOrWhy AxesOf(const std::vector<SymOp>& ops)
{
    std::vector<rvec3_t> axes;
    auto addAxis=[&](const rvec3_t& a)
    {
        for (const rvec3_t& b : axes) if (std::abs(a*b)>1.0-1e-8) return;   // the same axis (either sign)
        axes.push_back(a);
    };
    const Matrix3D<double> I(1,0,0, 0,1,0, 0,0,1);
    for (const SymOp& op : ops)
        for (double s : {+1.0, -1.0})
        {
            Matrix3D<double> Pr=I+op.W*s;   // 2x the projector onto the s eigenspace
            const double tr=Pr(0,0)+Pr(1,1)+Pr(2,2);
            if (std::abs(tr-2.0)>1e-8) continue;   // not rank 1 (an involution's projector has trace = rank, here doubled)
            rvec3_t best(0,0,0);
            for (int j=0; j<3; j++)
            {
                const rvec3_t col(Pr(0,j), Pr(1,j), Pr(2,j));
                if (norm(col)>norm(best)) best=col;
            }
            if (norm(best)>1e-8) addAxis(best/norm(best));
        }
    for (size_t i=0; i<axes.size(); i++)
        for (size_t j=i+1; j<axes.size(); j++)
            if (std::abs(axes[i]*axes[j])>1e-8)
            return AxesOrWhy::Fail("two of its axes are not perpendicular (turns by 120 or 60 degrees)");
    // Perpendicular, so at most three.  Complete with the lab axes, least aligned with the span first (Gram-Schmidt).
    const rvec3_t lab[3]={rvec3_t(1,0,0), rvec3_t(0,1,0), rvec3_t(0,0,1)};
    while (axes.size()<3)
    {
        int pick=-1; double least=1e300;
        for (int k=0; k<3; k++)
        {
            double proj=0.0; for (const rvec3_t& a : axes) proj+=(a*lab[k])*(a*lab[k]);
            if (proj<least-1e-12) { least=proj; pick=k; }
        }
        rvec3_t v=lab[pick];
        for (const rvec3_t& a : axes) v-=(a*v)*a;
        axes.push_back(v/norm(v));
    }
    // Match each lab axis to the frame axis closest to it (greedy on |cos|), sign positive: the identity when the deck is aligned.
    Matrix3D<double> F;
    std::vector<bool> used(3, false);
    for (int k=0; k<3; k++)
    {
        int best=-1; double bc=-1.0;
        for (int a=0; a<3; a++) if (!used[a] && std::abs(axes[a]*lab[k])>bc+1e-12) { bc=std::abs(axes[a]*lab[k]); best=a; }
        used[best]=true;
        const rvec3_t v=(axes[best]*lab[k]<0.0) ? -1.0*axes[best] : axes[best];
        F(0,k)=v.x; F(1,k)=v.y; F(2,k)=v.z;
    }
    for (size_t k=0; k<ops.size(); k++)
    {
        const Matrix3D<double> D=Transpose(F)*ops[k].W*F;
        for (int i=0; i<3; i++)
            for (int j=0; j<3; j++)
            {
                const double want = i!=j ? 0.0 : (D(i,i)>0.0 ? 1.0 : -1.0);
                if (std::abs(D(i,j)-want)>1e-8)
                return AxesOrWhy::Fail("operation "+std::to_string(k)+" does more than change signs on its axes (a turn by 120, 90 or 60 degrees)");
            }
    }
    return AxesOrWhy::Ok(F);
}

//! W on the axes \a F, as exact signs.
Matrix3D<double> SignsOn(const Matrix3D<double>& F, const Matrix3D<double>& W)
{
    const Matrix3D<double> M=Transpose(F)*W*F;
    return Matrix3D<double>(M(0,0)>0 ? 1 : -1,0,0, 0,M(1,1)>0 ? 1 : -1,0, 0,0,M(2,2)>0 ? 1 : -1);
}

//! \brief The axes \a F taken from the atoms: as exact as the coordinates, where the operations are exact only to the search that found them.
//!
//! An axis v is found through an operation that has it as its one direction with the sign s (a two-fold axis, s = 1; the normal of a mirror, s = -1).  With x an atom's place from
//! the centre and y its image's, x + s y = 2 (x.v) v exactly, so the largest such vector gives the axis.  When all of them vanish, every atom lies in the plane across v, and v is
//! that plane's normal, the largest cross product of two atoms' places.  When that vanishes too (across a linear molecule) nothing fixes the axis, and it stays.
Matrix3D<double> Sharpened(const Matrix3D<double>& F, const std::vector<Matrix3D<double>>& D, const std::vector<rvec3_t>& fromCentre, const SymmetryRelatedAtoms& atoms)
{
    const size_t N=fromCentre.size();
    rvec3_t axis[3];
    bool    fixed[3]={false, false, false};
    double  scale=0.0;
    for (const rvec3_t& x : fromCentre) scale=std::max(scale, norm(x));
    const double zero=1e-6*std::max(scale, 1.0);   // "vanishes": far below any bond, far above roundoff
    for (int j=0; j<3; j++)
    {
        axis[j]=rvec3_t(F(0,j), F(1,j), F(2,j));
        for (size_t k=0; k<D.size() && !fixed[j]; k++)
        {
            const double s=D[k](j,j);
            if (D[k]((j+1)%3,(j+1)%3)!=-s || D[k]((j+2)%3,(j+2)%3)!=-s) continue;   // axis j is not the one direction with this sign
            rvec3_t best(0,0,0);
            for (size_t a=0; a<N; a++)
            {
                const rvec3_t v=fromCentre[a]+s*fromCentre[atoms.ImageOf(k,a)];
                if (norm(v)>norm(best)) best=v;
            }
            if (norm(best)<=zero)   // every atom in the plane across the axis: its normal
                for (size_t a=0; a<N; a++)
                    for (size_t b=a+1; b<N; b++)
                    {
                        const rvec3_t v=Cross(fromCentre[a], fromCentre[b]);
                        if (norm(v)>norm(best)) best=v;
                    }
            if (norm(best)>zero*zero) { axis[j]=best/norm(best); fixed[j]=true; }   // either sign: the axes are pointed afterwards
        }
    }
    // Gram-Schmidt, the axes that the atoms fix first (they are orthogonal to roundoff already; this only removes the roundoff).
    int order[3], n=0;
    for (int j=0; j<3; j++) if ( fixed[j]) order[n++]=j;
    for (int j=0; j<3; j++) if (!fixed[j]) order[n++]=j;
    for (int a=0; a<3; a++)
    {
        rvec3_t v=axis[order[a]];
        for (int b=0; b<a; b++) v-=(axis[order[b]]*v)*axis[order[b]];
        axis[order[a]]=v/norm(v);
    }
    Matrix3D<double> P;
    for (int j=0; j<3; j++) { P(0,j)=axis[j].x; P(1,j)=axis[j].y; P(2,j)=axis[j].z; }
    return P;
}

//! The operations on Cartesian points, {W | c - W c}: they keep the centre \a c in place.
std::vector<SymOp> AboutCentre(const std::vector<SymOp>& ops, const rvec3_t& c)
{
    std::vector<SymOp> out;
    for (const SymOp& op : ops) out.push_back({op.W, c-op.W*c, op.sigma});
    return out;
}
}

SymmetryAxes::SymmetryAxes(const Matrix3D<double>& axes, std::vector<Matrix3D<double>> signs, std::vector<SymOp> ops, StructureSymmetryPtr symmetry,
                           StructureSymmetryPtr given, const rvec3_t& centre, double miss)
    : itsAxes(axes), itsSigns(std::move(signs)), itsOps(std::move(ops)), itsSymmetry(std::move(symmetry)), itsGiven(std::move(given)), itsCentre(centre), itsMiss(miss) {}

SymmetryAxes::Detected SymmetryAxes::Detect(const std::vector<int>& species, const std::vector<rvec3_t>& places, const std::vector<SymOp>& ops)
{
    if (species.size()!=places.size())
        throw std::invalid_argument("SymmetryAxes: "+std::to_string(species.size())+" species for "+std::to_string(places.size())+" positions");
    for (size_t k=0; k<ops.size(); k++)
        if (const std::string why=WhyNotPointOperation(ops[k]); !why.empty()) return Detected::Fail("operation "+std::to_string(k)+" "+why);
    const auto rough=AxesOf(ops);
    if (!rough) return Detected::Fail(rough.Error());

    std::vector<SymPoint> pts;
    for (const auto& [Z, r] : std::views::zip(species, places)) pts.push_back({Z, r});
    const rvec3_t c=Centroid(pts);
    std::vector<rvec3_t> fromCentre;
    for (const rvec3_t& r : places) fromCentre.push_back(r-c);
    // The nearest atom at ANY distance: how far off is too far is the caller's to say.
    const double any=std::numeric_limits<double>::infinity();
    const auto roughSymmetry=StructureSymmetry::Detect(species, places, AboutCentre(ops, c), any);
    if (!roughSymmetry) return Detected::Fail(roughSymmetry.Error());

    std::vector<Matrix3D<double>> signs;
    for (const SymOp& op : ops) signs.push_back(SignsOn(*rough, op.W));
    const Matrix3D<double> P=Sharpened(*rough, signs, fromCentre, **roughSymmetry);
    std::vector<SymOp> sharp;
    for (size_t k=0; k<ops.size(); k++) sharp.push_back({P*signs[k]*Transpose(P), ops[k].tau, ops[k].sigma});

    const auto axes=AxesOf(sharp);   // numbered and pointed again, now that they are exact
    if (!axes) throw std::logic_error("SymmetryAxes: the sharpened operations have no axes: "+axes.Error());
    for (size_t k=0; k<ops.size(); k++) signs[k]=SignsOn(*axes, sharp[k].W);
    sharp=AboutCentre(sharp, c);
    auto symmetry=StructureSymmetry::Detect(species, places, sharp, any);
    if (!symmetry) return Detected::Fail(symmetry.Error());
    const double miss=(*symmetry)->LargestMiss(places);
    return Detected::Ok(SymmetryAxes(*axes, std::move(signs), std::move(sharp), symmetry.TakeValue(), roughSymmetry.Value(), c, miss));
}

SymmetryAxes::Detected SymmetryAxes::Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, const StructureSymmetry& group)
{
    if (group.SpinPreserving()->NumOps()!=group.NumOps()) return Detected::Fail("an operation acts on the spin, which is not built for a molecule");
    std::vector<SymOp> ops;
    for (const Matrix3D<double>& W : group.Rotations()) ops.push_back({W, rvec3_t(0,0,0)});
    return Detect(species, positions, ops);
}

} // namespace qchem::Symmetry::Molecule
