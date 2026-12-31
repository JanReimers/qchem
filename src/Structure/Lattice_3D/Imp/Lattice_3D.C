// File: Structure/Lattice_3D/Imp/Lattice_3D.C Define a 3D infinite lattice.
module;
#include <cassert>

module qchem.Lattice_3D;
import std.compat;

import qchem.Blaze; //for op!= on blaze iterators (range-for over rvec3vec_t)
import qchem.LatticePoints;   // LatticePointsInSphere (V-STRUCTURE-ISP F2: images off the cell)
import qchem.Symmetry.StructureSymmetry;   // SiteRotations, SymmetryUnder
import qchem.Symmetry.Group;               // kExactTolerance: where a search for a group ends

namespace qchem {

//--------------------------------------------------------------------------
//
//  Construction zone.
//
// Lattice_3D::Lattice(            )
//     : itsUnitCell (            )
//     , itsLimits   (0,0,0       )
//     , itsAtoms    (new Molecule)
//     , itsTolerence(0.0001      )
// {}

Lattice_3D::Lattice_3D(const UnitCell& cell, const Vector3D<int>& Limits, double symmetryTol)
    : itsUnitCell (cell        )
    , itsLimits   (Limits      )
    , itsTolerence(0.0001      )
    , itsSymmetryTol(symmetryTol)
{}


//---------------------------------------------------------
//
//  Structure stuff.
//

ReciprocalLattice Lattice_3D::Reciprocal() const
{
    return ReciprocalLattice(itsUnitCell.MakeReciprocal());
}

std::shared_ptr<const Structure> Lattice_3D::GetStructure() const
{
    return std::make_shared<UnitCell>(itsUnitCell); // deep-copies the atom basis (Cartesian a.u.)
}

const Symmetry::Lattice_3D::SpaceGroup& Lattice_3D::GetSpaceGroup(std::optional<double> tolLength) const
{
    namespace SL = Symmetry::Lattice_3D;
    const double tol=tolLength.value_or(itsSymmetryTol);
    std::shared_ptr<const SL::SpaceGroup>& sg = itsSpaceGroups[tol];   // keyed by the EXACT tolerance asked
    if (!sg) sg = std::make_shared<const SL::SpaceGroup>(itsUnitCell.DetectSpaceGroup(tol));
    return *sg;
}

std::vector<Symmetry::Lattice_3D::SymOp> Lattice_3D::ShubnikovOps(const std::vector<int>& spins,
                                                                  std::optional<double> tolLength) const
{
    const double tol=tolLength.value_or(itsSymmetryTol);
    assert(spins.size()==itsUnitCell.GetNumAtoms() && "ShubnikovOps: one collinear label per atom, in atom order");
    // The operations of the space group that keep every moment, or reverse them all.  Picked from the closed space group they are a group themselves; a search of their own,
    // each operation within the tolerance by itself, gave a list that was none when an atom was a little off its symmetric place.
    const std::vector<Symmetry::SymOp>& spatial=GetSpaceGroup(tol).Ops();
    const Symmetry::StructureSymmetryPtr moves=SymmetryUnder(spatial, tol);
    std::vector<Symmetry::SymOp> ops;
    for (size_t k=0; k<spatial.size(); k++)
    {
        bool keeps=true, reverses=true;
        for (size_t a=0; a<spins.size(); a++)
        {
            const int there=spins[moves->ImageOf(k,a)];
            keeps    = keeps    && there== spins[a];
            reverses = reverses && there==-spins[a];
        }
        if (keeps || reverses) ops.push_back({spatial[k].W, spatial[k].tau, keeps ? Symmetry::SpinAction::None : Symmetry::SpinAction::Flip});   // no moments: every one keeps them
    }
    return ops;
}

std::vector<rmat3_t> Lattice_3D::SiteRotations(size_t atom, const std::vector<int>& spins, std::optional<double> tolLength) const
{
    const double tol=tolLength.value_or(itsSymmetryTol);
    const Structure& st = itsUnitCell;
    assert(atom<st.GetNumAtoms() && "SiteRotations: atom index outside the cell");
    std::vector<int> sp = spins.empty() ? std::vector<int>(st.GetNumAtoms(),0) : spins;
    return SymmetryUnder(ShubnikovOps(sp, tol), tol)->SpinPreserving()->RotationsAbout(atom);
}

Symmetry::StructureSymmetryPtr Lattice_3D::SymmetryUnder(const std::vector<Symmetry::SymOp>& ops, std::optional<double> tolLength) const
{
    // The detection placed every atom within tol of an atom of its species along each lattice vector: at most 3 tol in bohr.
    auto found=itsUnitCell.DetectSymmetry(ops, 4.0*tolLength.value_or(itsSymmetryTol));
    if (!found) throw std::logic_error("Lattice_3D::SymmetryUnder: the operations are not this lattice's: "+found.Error());
    return found.TakeValue();
}

namespace
{
//! Different operations of one site's group differ by far more than this in some element; one operation found from two sets of atoms by far less.
constexpr double kSameRotation=1e-2;

//! The rotation (or reflection) nearest to \a X, which is one but for a small error: Newton's iteration for the orthogonal polar factor.
rmat3_t NearestRotation(rmat3_t X)
{
    for (int i=0;i<6;i++) X=0.5*(X+Transpose(Invert(X)));   // the error is squared each time
    return X;
}

//! \brief The exact group nearest to \a G, whose members are each a little off, so that a product of two is a member only nearly.
//!
//! In a group \f$g=(gh)h^{-1}\f$ for every \a h.  The mean of the right-hand side over \a h, with the nearest member for \f$gh\f$, squares the error each time.
std::vector<rmat3_t> NearestGroup(std::vector<rmat3_t> G)
{
    const size_t n=G.size();
    std::vector<std::vector<size_t>> product(n, std::vector<size_t>(n));
    for (size_t g=0;g<n;g++) for (size_t h=0;h<n;h++)
    {
        const auto at=std::ranges::find_if(G, [&](const rmat3_t& X){return Symmetry::SameLinearPart(X, G[g]*G[h], kSameRotation);});
        if (at==G.end()) throw std::logic_error("NearestGroup: the product of two operations is missing");
        product[g][h]=size_t(at-G.begin());
    }
    for (int i=0;i<4;i++)
    {
        std::vector<rmat3_t> better(n);
        for (size_t g=0;g<n;g++)
        {
            rmat3_t sum(0,0,0, 0,0,0, 0,0,0);
            for (size_t h=0;h<n;h++) sum+=G[product[g][h]]*Transpose(G[h]);
            better[g]=NearestRotation(sum*(1.0/double(n)));
        }
        G=std::move(better);
    }
    return G;
}
}

SiteEnvironment Lattice_3D::SiteEnvironmentRotations(size_t atom, size_t coordinationSpheres, double tol) const
{
    const Structure& st = itsUnitCell;
    assert(atom<st.GetNumAtoms() && "SiteEnvironmentRotations: atom index outside the cell");
    assert(coordinationSpheres>=1);
    // The site and the cell's atoms, Cartesian.
    struct Pt { int Z; rvec3_t r; };
    std::vector<Pt> cell; rvec3_t site;
    { size_t i=0; for (const Site& a : st.Sites()) { cell.push_back({a.Z, a.R}); if (i==atom) site=a.R; i++; } }
    const Matrix3D<double>& A=itsUnitCell.GetCellMatrix();
    // Every image within a generous radius -- the images of the (coordinationSpheres) nearest distances are certainly
    // inside 3 cells in each direction for any sane cell; the CoordinationSphere cut below is what actually selects.
    std::vector<Pt> env;
    for (int i=-3;i<=3;i++) for (int j=-3;j<=3;j++) for (int k=-3;k<=3;k++)
    {
        const rvec3_t t=A*rvec3_t(i,j,k);
        for (const Pt& p : cell)
        {
            const rvec3_t d=p.r+t-site;
            if (norm(d)>tol) env.push_back({p.Z, d});
        }
    }
    // The first (coordinationSpheres) distinct distances.
    std::vector<double> dist; for (const Pt& p : env) dist.push_back(norm(p.r));
    std::sort(dist.begin(), dist.end());
    std::vector<double> distinct;
    for (double d : dist) if (distinct.empty() || d-distinct.back()>tol*std::max(1.0,d)) distinct.push_back(d);
    const double rcut = (coordinationSpheres<=distinct.size() ? distinct[coordinationSpheres-1] : distinct.back()) * (1.0+tol);
    std::vector<Pt> cl; for (const Pt& p : env) if (norm(p.r)<=rcut) cl.push_back(p);
    std::vector<Pt> firstSphere; for (const Pt& p : cl) if (norm(p.r)<=distinct[0]*(1.0+tol)) firstSphere.push_back(p);
    // A non-coplanar reference triple from the first CoordinationSphere (fall back to the whole cluster if the first
    // CoordinationSphere is planar or too small -- a linear/planar coordination).
    auto triple=[&](const std::vector<Pt>& pts, size_t& a, size_t& b, size_t& c)
    {
        for (a=0;a<pts.size();a++) for (b=a+1;b<pts.size();b++) for (c=b+1;c<pts.size();c++)
        {
            Matrix3D<double> M(pts[a].r.x,pts[b].r.x,pts[c].r.x, pts[a].r.y,pts[b].r.y,pts[c].r.y, pts[a].r.z,pts[b].r.z,pts[c].r.z);
            if (std::abs(Determinant(M))>1e-6*std::pow(norm(pts[a].r),3)) return true;
        }
        return false;
    };
    size_t ia,ib,ic;
    const bool fromFirstSphere=triple(firstSphere, ia, ib, ic);
    if (!fromFirstSphere && !triple(cl, ia, ib, ic))
    {
        // A PLANAR environment still has a finite point group (rutile O: its three Ti and its nearest O all lie in
        // one (1-10) mirror plane, so every one of the first three CoordinationSpheres is coplanar -- found 2026-10-21 on the
        // ortho-atomic O 2p spectators).  Every symmetry of a planar set maps the plane onto itself, hence its
        // normal n onto +-n: two MARKER points at +-n (Z = -1, never an atom) make the cluster non-coplanar
        // without adding or removing a symmetry.  Only a COLLINEAR environment (an infinite group) has no answer.
        rvec3_t n(0,0,0);
        for (size_t a=0;a<cl.size() && norm(n)==0.0;a++) for (size_t b=a+1;b<cl.size();b++)
        {
            const rvec3_t x=Cross(cl[a].r, cl[b].r);
            if (norm(x)>1e-6*norm(cl[a].r)*norm(cl[b].r)) { n=x/norm(x); break; }
        }
        if (norm(n)==0.0)
            throw std::runtime_error("SiteEnvironmentRotations: the site's environment is collinear -- no finite point group from it");
        cl.push_back({-1,  distinct[0]*n});
        cl.push_back({-1, -distinct[0]*n});
        [[maybe_unused]] const bool found=triple(cl, ia, ib, ic);
        assert(found && "SiteEnvironmentRotations: the plane-normal markers must lift a planar cluster out of the plane");
    }
    const std::vector<Pt>& ref = fromFirstSphere ? firstSphere : cl;
    const Matrix3D<double> Am(ref[ia].r.x,ref[ib].r.x,ref[ic].r.x, ref[ia].r.y,ref[ib].r.y,ref[ic].r.y, ref[ia].r.z,ref[ib].r.z,ref[ic].r.z);
    const Matrix3D<double> Ainv=Invert(Am);
    // THE CANDIDATES, in the order of the triples, each with its largest miss: how far it leaves an atom from one of its species, divided by the atom's distance in bohr
    // (or by 1, for a nearer one).
    struct Candidate { rmat3_t R; double miss; };
    std::vector<Candidate> candidates;
    auto largestMiss=[&](const rmat3_t& R)
    {
        double worst=0.0;
        for (const Pt& p : cl)
        {
            const rvec3_t q=R*p.r;
            double nearest=std::numeric_limits<double>::infinity();
            for (const Pt& o : cl) if (o.Z==p.Z) nearest=std::min(nearest, norm(o.r-q));
            worst=std::max(worst, nearest/std::max(1.0,norm(q)));
        }
        return worst;
    };
    for (size_t a=0;a<ref.size();a++) if (ref[a].Z==ref[ia].Z)
    for (size_t b=0;b<ref.size();b++) if (b!=a && ref[b].Z==ref[ib].Z)
    for (size_t c=0;c<ref.size();c++) if (c!=a && c!=b && ref[c].Z==ref[ic].Z)
    {
        const Matrix3D<double> Bm(ref[a].r.x,ref[b].r.x,ref[c].r.x, ref[a].r.y,ref[b].r.y,ref[c].r.y, ref[a].r.z,ref[b].r.z,ref[c].r.z);
        if (!Symmetry::SameLinearPart(Transpose(Bm*Ainv)*(Bm*Ainv), rmat3_t(), kSameRotation)) continue;   // not a rotation, not even one that is a little off
        const rmat3_t X=NearestRotation(Bm*Ainv);
        if (const double miss=largestMiss(X); miss<=tol) candidates.push_back({X, miss});
    }
    auto has=[&](const std::vector<rmat3_t>& G, const rmat3_t& X) {return std::ranges::any_of(G, [&](const rmat3_t& Y){return Symmetry::SameLinearPart(X, Y, kSameRotation);});};
    std::vector<int> species; std::vector<rvec3_t> places;
    for (const Pt& p : cl) {species.push_back(p.Z); places.push_back(p.r);}
    // NEAR a symmetric geometry the candidates within a tolerance need not form a group, so the tolerance halves until they do, as UnitCell does for the space group.  The site's own
    // rotations must stay among them.  If they do not, the answer is the site's own group, the smallest that the caller can use.
    const std::vector<rmat3_t> own=SiteRotations(atom, {});
    for (double t=tol; t>=0.5*Symmetry::kExactTolerance.length; t*=0.5)
    {
        std::vector<rmat3_t> R;
        for (const Candidate& c : candidates) if (c.miss<=t && !has(R, c.R)) R.push_back(c.R);
        if (!std::ranges::all_of(own, [&](const rmat3_t& X){return has(R, X);})) return {own, t, true};   // a smaller tolerance finds no more
        std::vector<Symmetry::SymOp> ops;
        for (const rmat3_t& X : R) ops.push_back({X, rvec3_t(0,0,0)});
        if (Symmetry::StructureSymmetry::Detect(species, places, ops, t*std::max(1.0,rcut))) return {NearestGroup(R), t, false};
    }
    return {own, 0.0, true};
}


//----------------------------------------------------------
//
//  Simple lattice questions.
//
size_t Lattice_3D::GetNumSites() const
{
    return GetNumBasisSites() * GetNumUnitCells();
}

size_t Lattice_3D::GetNumBasisSites() const
{
    return itsUnitCell.GetNumAtoms();
}

size_t Lattice_3D::GetNumUnitCells() const
{
    return itsLimits.x * itsLimits.y * itsLimits.z;
}

//------------------------------------------------------------------
//
//  Coordinate to site number translations.
//
size_t Lattice_3D::GetSiteNumber(const rvec3_t& r) const
{
    rvec3_t basis;
    Vector3D<int> cell;
    SplitCoordinate(r,basis,cell);

    size_t ib = Find(basis); //Find within tolerence.
    assert (ib<GetNumBasisSites());

    size_t sitenum=ib + GetNumBasisSites()*(cell.z + itsLimits.z*(cell.y + itsLimits.y*cell.x));
    assert(sitenum<GetNumSites());
    // std::cout << "GetCoordinate(sitenum)="  << GetCoordinate(sitenum) << std::endl;
    // std::cout << "rvec3_t(cell.x,cell.y,cell.z)="  << rvec3_t(cell.x,cell.y,cell.z) << std::endl;
    // std::cout << "basis="  << basis << std::endl;
    assert(itsUnitCell.GetDistance(GetCoordinate(sitenum)-rvec3_t(cell.x,cell.y,cell.z)-basis) < itsTolerence);
    return sitenum;
}

size_t Lattice_3D::GetBasisNumber(const rvec3_t& r) const
{
    rvec3_t basis;
    Vector3D<int> cell;
    SplitCoordinate(r,basis,cell);

    size_t ret=Find(basis);
    assert(ret<GetNumBasisSites());
    return ret;
}

size_t Lattice_3D::GetBasisNumber(size_t SiteNumber) const
{
    assert(SiteNumber<GetNumSites());
    return SiteNumber%GetNumBasisSites();
}

void Lattice_3D::SplitCoordinate(const rvec3_t& r, rvec3_t& basis, Vector3D<int>& cell) const
{
    cell.x=(int)floor(r.x);
    cell.y=(int)floor(r.y);
    cell.z=(int)floor(r.z);

    basis.x=r.x-cell.x;
    basis.y=r.y-cell.y;
    basis.z=r.z-cell.z;

    cell.x = cell.x%itsLimits.x;
    cell.y = cell.y%itsLimits.y;
    cell.z = cell.z%itsLimits.z;

    if (cell.x < 0) cell.x+=itsLimits.x;
    if (cell.y < 0) cell.y+=itsLimits.y;
    if (cell.z < 0) cell.z+=itsLimits.z;
}

Vector3D<int> Lattice_3D::GetCellCoord (const rvec3_t& r) const
{
    rvec3_t basis;
    Vector3D<int> ret;
    SplitCoordinate(r,basis,ret);
    return ret;
}


rvec3_t Lattice_3D::GetCoordinate(size_t SiteNumber) const
{
    assert(SiteNumber<GetNumSites());
    size_t ib=GetBasisNumber(SiteNumber);
    rvec3_t ret=GetBasisVector(ib);

    SiteNumber-=ib;
    SiteNumber/=GetNumBasisSites();
    int iz=SiteNumber%itsLimits.z;
    assert(iz>=0);
    assert(iz<itsLimits.z);

    SiteNumber-=iz;
    SiteNumber/=itsLimits.z;
    int iy=SiteNumber%itsLimits.y;
    assert(iy>=0);
    assert(iy<itsLimits.y);

    SiteNumber-=iy;
    SiteNumber/=itsLimits.y;
    int ix=SiteNumber;
    assert(ix>=0);
    assert(ix<itsLimits.x);

    ret+=rvec3_t(ix,iy,iz);
    return ret;
}

//----------------------------------------------------------
//
//  Advanced lattice questions.
//
rvec_t Lattice_3D::GetDistances(size_t NumCoordinationSpheres) const
{
    double maxd=itsUnitCell.GetMinimumCellEdge()*NumCoordinationSpheres; //Initial guess.
    std::vector<double> distances; //scratch buffer: built by push_back, then sorted

    rvec3vec_t super_cells=GetSuperCells(maxd);

    for (const Site& a1 : itsUnitCell.Sites())
        for (const Site& a2 : itsUnitCell.Sites())
            for (auto& c:super_cells)
            {
                double d=itsUnitCell.GetDistance(c + a2.R - a1.R);
                if(d>0 && d<=maxd && Find(d,distances)==distances.size()) distances.push_back(d);
            }

    std::sort(distances.begin(),distances.end());
    assert(distances.size()>=NumCoordinationSpheres); //guess radius minEdge*NumCoordinationSpheres should be ample
    return rvec_t(std::min(NumCoordinationSpheres,distances.size()),distances.data());
}

rvec3vec_t Lattice_3D::GetBonds(size_t BasisNumber, double Distance) const
{
    assert(BasisNumber<GetNumBasisSites());
    assert(Distance>0);

    std::vector<rvec3_t> ret; //scratch buffer: size not known up front
    rvec3_t rb=GetBasisVector(BasisNumber);
    rvec3vec_t super_cells=GetSuperCells(Distance);

    for (const Site& a : itsUnitCell.Sites())
        for (auto& c:super_cells)
        {
            rvec3_t bond = a.R + c - rb;
            double mbond=itsUnitCell.GetDistance(bond);
            if (fabs(mbond-Distance) < itsTolerence) ret.push_back(bond);
        }
    return rvec3vec_t(ret.size(),ret.data());
}

rvec3vec_t Lattice_3D::GetBondsInSphere(size_t BasisNumber, double Distance) const
{
    assert(BasisNumber<GetNumBasisSites());
    assert(Distance>0);

    std::vector<rvec3_t> ret; //scratch buffer: size not known up front
    rvec3_t rb=GetBasisVector(BasisNumber);
    rvec3vec_t super_cells=GetSuperCells(Distance);

    for (const Site& a : itsUnitCell.Sites())
        for (auto& c:super_cells)
        {
            rvec3_t bond = a.R + c - rb;
            double mbond=itsUnitCell.GetDistance(bond);
            if (mbond<Distance+itsTolerence) ret.push_back(bond);
        }
    return rvec3vec_t(ret.size(),ret.data());
}

std::vector<ivec3_t>  Lattice_3D::TranslationsInSphere(double rmax) const
{
    return LatticePointsInSphere(itsUnitCell, rmax); //direct lattice vectors R within rmax
}
//--------------------------------------------------------
//
//  Private unitilities.
//
size_t  Lattice_3D::Find(const rvec3_t& r) const //Search within the primary unit cell.
{
    size_t ret=GetNumBasisSites();
    size_t i=0;
    for (const Site& a : itsUnitCell.Sites())
    {
        if (itsUnitCell.GetDistance(r - a.R) < itsTolerence)
        {
            ret=i;
            break;
        }
        i++;
    } 
    return ret;
}

size_t  Lattice_3D::Find(double r,const std::vector<double>& lis) const
{
    size_t ret=lis.size();
    size_t i=0;
    for (std::vector<double>::const_iterator b(lis.begin()); b!=lis.end(); b++,i++) if (fabs(r-*b) < itsTolerence)
        {
            ret=i;
            break;
        }
    return ret;
}

rvec3vec_t Lattice_3D::GetSuperCells(double MaxDistance) const
{
    Vector3D<int> nc=LatticePointBounds(itsUnitCell, MaxDistance);
    rvec3vec_t ret((2*nc.x+1)*(2*nc.y+1)*(2*nc.z+1)); //full box, size known up front
    size_t k=0;
    for (int ix=-nc.x; ix<=nc.x; ix++)
        for (int iy=-nc.y; iy<=nc.y; iy++)
            for (int iz=-nc.z; iz<=nc.z; iz++)
                ret[k++]=ivec3_t(ix,iy,iz);
    return ret;
}

rvec3_t Lattice_3D::GetBasisVector(size_t BasisNumber) const
{
    assert(BasisNumber<GetNumBasisSites());
    rvec3_t ret;
    {
        for (const Site& b : itsUnitCell.Sites())
        {
            if (BasisNumber==0)
            {
                ret=b.R;
                break;
            }
            BasisNumber--;
        }
    }
    return ret;
}

using std::endl;
void Lattice_3D::Save(StateSink& s) const
{
    itsUnitCell.Save(s);
    s.Write("kMesh", std::vector<std::int64_t>{itsLimits.x, itsLimits.y, itsLimits.z});
}





} // namespace qchem