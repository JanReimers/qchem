// File: Symmetry/Imp/StructureSymmetry.C  The one class that holds a structure's operations: each atom's image, the averages over the group, and the moves that keep it.
module qchem.Symmetry.StructureSymmetry;
import std.compat;
import qchem.Vector3D;   // norm
import qchem.Blaze;      // eigen
import qchem.NanMax;     // a NaN miss must not read as zero
import qchem.Symmetry.PointIndex;
import qchem.Symmetry.Lattice_3D.Internal.SpaceGroup;    // the search in a crystal
import qchem.Symmetry.Molecule.Internal.PointGroup;      // the search in a molecule
import qchem.Symmetry.Molecule.SortingGroup;             // what is left of a group too large for the search
import qchem.Symmetry.Lattice_3D.Internal.Fold;          // FoldPoints, MapsMeshOntoItself
import qchem.Symmetry.Lattice_3D.Internal.BZReduction;   // ReduceToIBZ

namespace qchem::Symmetry
{

class StructureSymmetryImp : public virtual StructureSymmetry
{
public:
    StructureSymmetryImp(const rmat3_t& A, bool periodic, const std::vector<SymOp>& ops);
    //! Finds the images.  Empty when the operations fit the atoms and are a group, else the reason why not.
    std::string Search(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);

    size_t  NumAtoms() const override {return itsRepresentative.size();}
    size_t  NumOps  () const override {return itsOps.size();}
    size_t  ImageOf(size_t op, size_t atom) const override {return itsImage[op][atom];}
    ivec3_t LatticeShift(size_t op, size_t atom) const override {return itsShift[op][atom];}
    const std::vector<rmat3_t>& Rotations() const override {return itsRotations;}
    size_t         RepresentativeOf(size_t atom) const override {return itsRepresentative[atom];}
    const rmat3_t& RotationFromRepresentative(size_t atom) const override {return itsRotations[itsOpFromRepresentative[atom]];}
    std::vector<rmat3_t> RotationsAbout(size_t atom) const override;
    void Average(rvec3vec_t& perAtom) const override;
    void Average(rmat3_t& tensor) const override;

    rmat_t               Displacements() const override;
    std::vector<rmat3_t> Strains() const override;
    double LargestMiss(const std::vector<rvec3_t>& positions) const override;

    std::string          PointGroupName    () const override;
    GroupPtr             MakeGroup         (const GroupTolerance& tol) const override;
    StructureSymmetryPtr WithAxisOrder     (int n) const override;
    //! The operations that keep all moments or reverse them all, with their action on the spin.
    StructureSymmetryPtr WithMoments       (const std::vector<int>& moments) const;

    //! What a linear molecule needs to turn by another angle.
    struct LinearMolecule
    {
        rvec3_t              centre, axis;
        bool                 twoEqualEnds;
        std::vector<int>     species;
        std::vector<rvec3_t> positions;
        double               tol;
    };
    void IsLinear(LinearMolecule molecule) {itsLinear=std::move(molecule);}

    Detected             At                (const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol) const override;
    bool                 SameOperations    (const StructureSymmetry& other) const override;
    StructureSymmetryPtr SpinPreserving    () const override;
    StructureSymmetryPtr WithoutTranslation() const override;
    StructureSymmetryPtr KeepingKMesh      (const ivec3_t& N, const rvec3_t& shift) const override;
    Outcome<NamedSubgroup,NoSuchSubgroup> Named(std::string_view name, const std::optional<rvec3_t>& z, const std::optional<rvec3_t>& x) const override;
    Detected             WithRotationsOf   (const StructureSymmetry& group) const override;
    bool                 Contains          (const SymOp& op) const override;
    std::shared_ptr<const StarGroup> MakeStarGroup() const override {return std::make_shared<const StarGroup>(itsOps);}
    std::shared_ptr<const SpinPairGroup> MakeSpinPairGroup() const override {return std::make_shared<const SpinPairGroup>(itsOps);}
    Lattice_3D::IBZMesh  IrreducibleKPoints(const ivec3_t& N, const rvec3_t& shift) const override;
    Outcome<std::shared_ptr<const SymmetryRelatedPoints>,PointsMissed> RelatedPoints(const std::vector<rvec3_t>& points, double tol) const override;
    WeightedPoints WithAllImages(const std::vector<rvec3_t>& points, const std::vector<double>& weights, double tol) const override;
    //! No new search: a subgroup moves the atoms as the group does.
    Detected       Subgroup     (const std::vector<size_t>& operations) const override;
    std::shared_ptr<const SymmetryRelatedOrbitals> RelatedOrbitals(const std::vector<SymmetryRelatedOrbitals::Block>& blocks) const override;
    std::shared_ptr<const SymmetryRelatedPairs> RelatedPairs(const SeedList& functions, const rvec3_t& k, double tol) const override;
    std::string    WhyChanged   (const Representation<double>& functions, const rsmat_t& M, double tol) const override;

protected:
    const std::vector<SymOp>& Operations() const override {return itsOps;}
private:
    //! The operations that \a keeps accepts, by a rule that picks a subgroup of any group.  Throws when it does not.
    StructureSymmetryPtr Subgroup(const char* which, const std::function<bool(const SymOp&)>& keeps) const;
    void                 RequireCrystal(const char* who) const;
    //! Another group as the one class that there is.  Throws for any other.
    static const StructureSymmetryImp& OneOfOurs(const StructureSymmetry& other, const char* who);
    //! The operations that keep the spin and whose matrix is one of \a matrices, or which of these is missing.
    Detected             WithMatrices(const std::vector<rmat3_t>& matrices) const;
    std::string FindRelatedAtoms();                       //!< from the images; empty, or the reason why the operations are not a group
    rvec3_t NearestTranslation(const rvec3_t& d) const;   //!< the lattice vector nearest to d, in whole numbers; zero in a molecule
    bool    IsClosed() const;                             //!< is the product of any two operations one of them?

    rmat3_t                           itsA;          //!< the axes the positions use, in columns, in bohr: the identity for a molecule
    bool                              itsPeriodic;
    std::vector<SymOp>                itsOps;
    std::vector<rmat3_t>              itsRotations;
    std::vector<std::vector<size_t>>  itsImage;      //!< [op][atom]
    std::vector<std::vector<ivec3_t>> itsShift;      //!< [op][atom]
    std::vector<size_t>               itsRepresentative;
    std::vector<size_t>               itsOpFromRepresentative;
    std::optional<LinearMolecule>     itsLinear;     //!< for the whole group of a linear molecule; a subgroup has none
};

StructureSymmetryImp::StructureSymmetryImp(const rmat3_t& A, bool periodic, const std::vector<SymOp>& ops)
    : itsA(A), itsPeriodic(periodic), itsOps(ops)
{
    if (ops.empty()) throw std::invalid_argument("StructureSymmetry::Detect: no operations (the identity alone is the group without symmetry)");
    const rmat3_t Ainv=Invert(A);
    for (const SymOp& op : ops) itsRotations.push_back(periodic ? A*op.W*Ainv : op.W);
}

rvec3_t StructureSymmetryImp::NearestTranslation(const rvec3_t& d) const
{
    return itsPeriodic ? rvec3_t(std::round(d.x), std::round(d.y), std::round(d.z)) : rvec3_t(0,0,0);
}

std::string StructureSymmetryImp::Search(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    const size_t N=positions.size(), nops=itsOps.size();
    if (species.size()!=N)
        throw std::invalid_argument("StructureSymmetry::Detect: "+std::to_string(species.size())+" species for "+std::to_string(N)+" atoms");
    if (!(tol>0.0)) throw std::invalid_argument("StructureSymmetry::Detect: the tolerance must be positive");
    const size_t none=N;
    auto atomName=[&](size_t a) {return "atom "+std::to_string(a)+" (species "+std::to_string(species[a])+")";};

    itsImage.assign(nops, std::vector<size_t>(N));
    itsShift.assign(nops, std::vector<ivec3_t>(N));
    for (size_t k=0; k<nops; k++)
    {
        std::vector<size_t> source(N, none);   // the atom that landed on each atom
        for (size_t a=0; a<N; a++)
        {
            const rvec3_t image=itsOps[k].W*positions[a]+itsOps[k].tau;
            double nearest=std::numeric_limits<double>::infinity();
            size_t b=none;
            for (size_t c=0; c<N; c++)
            {
                if (species[c]!=species[a]) continue;
                const rvec3_t d=image-positions[c];
                if (const double miss=norm(itsA*(d-NearestTranslation(d))); miss<nearest) {nearest=miss; b=c;}
            }
            if (b==none || nearest>tol)
            {
                std::ostringstream os;
                os<<"operation "<<k<<" takes "<<atomName(a)<<" to a place "<<nearest<<" bohr from the nearest atom of its species (tolerance "<<tol<<" bohr)";
                return os.str();
            }
            if (source[b]!=none)
                return "operation "+std::to_string(k)+" takes "+atomName(source[b])+" and "+atomName(a)+" both to atom "+std::to_string(b);
            source[b]=a;
            const rvec3_t n=NearestTranslation(image-positions[b]);
            itsImage[k][a]=b;
            itsShift[k][a]=ivec3_t(int(n.x), int(n.y), int(n.z));
        }
    }
    return FindRelatedAtoms();
}

std::string StructureSymmetryImp::FindRelatedAtoms()
{
    const size_t nops=itsOps.size(), N=itsImage[0].size(), none=N;
    // THE ORBITS.  In a group, every operation takes the representative to an atom of its orbit, and each atom of the orbit is reached equally often.
    itsRepresentative      .assign(N, none);
    itsOpFromRepresentative.assign(N, 0);
    for (size_t r=0; r<N; r++)
    {
        if (itsRepresentative[r]!=none) continue;
        std::vector<size_t> reached(N, 0);
        bool isGroup=true;
        for (size_t k=0; k<nops; k++)
        {
            const size_t b=itsImage[k][r];
            if (reached[b]++>0) continue;
            isGroup = isGroup && itsRepresentative[b]==none;   // else b belongs to an orbit that does not reach back to r
            itsRepresentative      [b]=r;
            itsOpFromRepresentative[b]=k;
        }
        for (size_t n : reached) isGroup = isGroup && (n==0 || n==reached[r]);   // without the identity, r itself may never be reached: 0 against the others' n
        if (!isGroup) return "the operations are not a group: they do not take atom "+std::to_string(r)+" and the atoms related to it into each other equally often";
    }
    if (!IsClosed()) return "the operations are not a group: the product of two of them is missing";
    return {};
}

// Its rotation and the atom it takes atom 0 to fix an operation, up to a lattice vector, so no tolerance on the translations is needed.  The margin on the rotations is wide:
// different ones that a crystal or a molecule has differ by far more, and found ones are a little off.
bool StructureSymmetryImp::IsClosed() const
{
    auto same=[](const rmat3_t& a, const rmat3_t& b) {for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (!(std::fabs(a(i,j)-b(i,j))<1e-2)) return false; return true;};
    const bool noAtoms=NumAtoms()==0;
    std::vector<std::vector<size_t>> takingAtom0To(noAtoms ? 1 : NumAtoms());
    for (size_t k=0; k<NumOps(); k++) takingAtom0To[noAtoms ? 0 : ImageOf(k, 0)].push_back(k);
    for (size_t p=0; p<NumOps(); p++)
        for (size_t q=0; q<NumOps(); q++)   // first q, then p
        {
            const rmat3_t R=itsRotations[p]*itsRotations[q];
            const auto& candidates=takingAtom0To[noAtoms ? 0 : ImageOf(p, ImageOf(q, 0))];
            const SpinAction s= itsOps[p].sigma==itsOps[q].sigma ? SpinAction::None : SpinAction::Flip;
            if (std::ranges::none_of(candidates, [&](size_t k) {return itsOps[k].sigma==s && same(R, itsRotations[k]);})) return false;
        }
    return true;
}

//------------------------------------------------------------------------------------------------------------------------------------
StructureSymmetry::Detected StructureSymmetryImp::At(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol) const
{
    return itsPeriodic ? Detect(A, species, positions, itsOps, tol) : Detect(species, positions, itsOps, tol);
}

const StructureSymmetryImp& StructureSymmetryImp::OneOfOurs(const StructureSymmetry& other, const char* who)
{
    const auto* o=dynamic_cast<const StructureSymmetryImp*>(&other);
    if (!o) throw std::logic_error(std::string("StructureSymmetry::")+who+": a group that qcSymmetry did not make");
    return *o;
}

bool StructureSymmetryImp::SameOperations(const StructureSymmetry& other) const
{
    const StructureSymmetryImp& o=OneOfOurs(other, "SameOperations");
    return &o==this || std::ranges::equal(itsOps, o.itsOps, [](const SymOp& a, const SymOp& b) {return a.sigma==b.sigma && SameSpatial(a, b);});
}

//------------------------------------------------------------------------------------------------------------------------------------
// The subgroups.

StructureSymmetry::Detected StructureSymmetryImp::Subgroup(const std::vector<size_t>& keep) const
{
    if (keep.empty()) throw std::invalid_argument("StructureSymmetry::Subgroup: no operations are listed");
    std::vector<char> listed(NumOps(), false);
    for (size_t k : keep)
    {
        if (k>=NumOps() || listed[k]) throw std::invalid_argument("StructureSymmetry::Subgroup: operation "+std::to_string(k)+" of "+std::to_string(NumOps())+" is not there, or is listed twice");
        listed[k]=true;
    }
    auto part=std::make_shared<StructureSymmetryImp>(*this);
    auto rows=[&](auto& all) {std::remove_reference_t<decltype(all)> some; for (size_t k : keep) some.push_back(all[k]); all=std::move(some);};
    rows(part->itsOps); rows(part->itsRotations); rows(part->itsImage); rows(part->itsShift);
    if (keep.size()<NumOps()) part->itsLinear.reset();
    std::string why=part->FindRelatedAtoms();
    return why.empty() ? Detected::Ok(std::move(part)) : Detected::Fail(std::move(why));
}

StructureSymmetryPtr StructureSymmetryImp::Subgroup(const char* which, const std::function<bool(const SymOp&)>& keeps) const
{
    std::vector<size_t> keep;
    for (size_t k=0; k<NumOps(); k++) if (keeps(itsOps[k])) keep.push_back(k);
    auto part= keep.empty() ? Detected::Fail("there are none") : Subgroup(keep);
    if (!part) throw std::logic_error(std::string("StructureSymmetry: the operations ")+which+" are no subgroup: "+part.Error());
    return part.TakeValue();
}

void StructureSymmetryImp::RequireCrystal(const char* who) const
{
    if (!itsPeriodic) throw std::logic_error(std::string("StructureSymmetry::")+who+": for a crystal only");
}

StructureSymmetryPtr StructureSymmetryImp::SpinPreserving() const
{
    return Subgroup("that keep the spin", [](const SymOp& op) {return op.sigma==SpinAction::None;});
}

// A whole number and not literally zero: the translations of a magnetic group are not reduced.
StructureSymmetryPtr StructureSymmetryImp::WithoutTranslation() const
{
    std::vector<const SymOp*> kept;
    return Subgroup("without a translation", [&](const SymOp& op)
    {
        const rvec3_t d=op.tau-NearestTranslation(op.tau);
        if (!(std::fabs(d.x)<1e-9 && std::fabs(d.y)<1e-9 && std::fabs(d.z)<1e-9)) return false;
        for (const SymOp* k : kept) if (k->sigma==op.sigma && SameLinearPart(k->W, op.W, 1e-9)) return false;
        kept.push_back(&op);
        return true;
    });
}

StructureSymmetryPtr StructureSymmetryImp::KeepingKMesh(const ivec3_t& N, const rvec3_t& shift) const
{
    RequireCrystal("KeepingKMesh");
    return Subgroup("that keep the k mesh", [&](const SymOp& op) {return Lattice_3D::MapsMeshOntoItself(Transpose(op.W), N, shift);});
}

bool NamedSubgroup::operator==(const NamedSubgroup& other) const {return name==other.name && symmetry->SameOperations(*other.symmetry);}

namespace
{
bool IsZero(const rvec3_t& a) {return a*a==0.0;}
bool IsAcross(const rvec3_t& a, const rvec3_t& b) {return std::fabs(a*b)<=1e-3*std::sqrt((a*a)*(b*b));}

//! Is \a W, along the lattice vectors, a matrix of whole numbers?
bool MapsTheLattice(const rmat3_t& W)
{
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(W(i,j)-std::round(W(i,j)))>1e-6) return false;
    return true;
}
} //anon

Outcome<NamedSubgroup,NoSuchSubgroup> StructureSymmetryImp::Named(std::string_view name, const std::optional<rvec3_t>& statedZ, const std::optional<rvec3_t>& statedX) const
{
    RequireCrystal("Named");
    using Found=Outcome<NamedSubgroup,NoSuchSubgroup>;
    using Fault=NoSuchSubgroup::Fault;
    const rmat3_t Ainv=Invert(itsA);
    const rvec3_t z=statedZ.value_or(rvec3_t(0,0,1));
    auto alongTheLattice=[&](const rvec3_t& x)
    {
        std::vector<Molecule::NamedOperation> ops=Molecule::OperationsOnAxes(name, z, x);
        for (auto& op : ops) op.W=Ainv*op.W*itsA;
        return ops;
    };
    auto across=[&]() -> rvec3_t
    {
        const std::vector<rvec3_t> axes{{1,0,0},{0,1,0},{0,0,1}}, diagonals{{1,-1,0},{1,1,0},{0,1,-1},{0,1,1},{1,0,-1},{1,0,1}};
        for (const auto* some : {&axes, &diagonals})
            for (const rvec3_t& x : *some)
                if (IsAcross(z,x) && std::ranges::all_of(alongTheLattice(x), MapsTheLattice, &Molecule::NamedOperation::W)) return x;
        // None suits.  Any axis across z names the operation that fails: when the one of z holds, the two others fail together, one being the other times it.
        return Cross(z, std::fabs(z.x)<0.9*std::sqrt(z*z) ? rvec3_t(1,0,0) : rvec3_t(0,1,0));
    };
    if (IsZero(z))                   return Found::Fail({Fault::Axes, "its axis z is the zero vector"});
    if (statedX && IsZero(*statedX)) return Found::Fail({Fault::Axes, "its axis x is the zero vector"});
    const rvec3_t x=statedX ? *statedX : across();
    if (!IsAcross(z,x))              return Found::Fail({Fault::Axes, "its z and x are not perpendicular"});

    std::vector<rmat3_t> matrices;
    for (const Molecule::NamedOperation& op : alongTheLattice(x))
    {
        if (!MapsTheLattice(op.W)) return Found::Fail({Fault::Lattice, "its operation "+op.name+" does not map the lattice onto itself"});
        matrices.push_back(op.W);
    }
    auto symmetry=WithMatrices(matrices);
    if (!symmetry) return Found::Fail({Fault::Atoms, symmetry.Error()});
    return Found::Ok({std::string(name), symmetry.TakeValue(), z, x});
}

StructureSymmetry::Detected StructureSymmetryImp::WithRotationsOf(const StructureSymmetry& group) const
{
    std::vector<rmat3_t> matrices;
    for (const SymOp& op : OneOfOurs(group, "WithRotationsOf").itsOps) matrices.push_back(op.W);
    return WithMatrices(matrices);
}

StructureSymmetry::Detected StructureSymmetryImp::WithMatrices(const std::vector<rmat3_t>& matrices) const
{
    std::vector<size_t> keep;
    std::vector<char> have(matrices.size(), false);
    for (size_t k=0; k<NumOps(); k++)
    {
        if (itsOps[k].sigma!=SpinAction::None) continue;
        bool listed=false;
        for (size_t m=0; m<matrices.size(); m++) if (SameLinearPart(matrices[m], itsOps[k].W, 1e-6)) have[m]=listed=true;
        if (listed) keep.push_back(k);
    }
    const bool magnetic=std::ranges::any_of(itsOps, [](const SymOp& op) {return op.sigma==SpinAction::Flip;});
    for (size_t m=0; m<matrices.size(); m++)
        if (!have[m])
            return Detected::Fail("its operation #"+std::to_string(m+1)+" is not "+(magnetic ? "a spin-preserving operation of the structure's magnetic group"
                                                                                             : "an operation of the structure's group")+" (with any translation)");
    return Subgroup(keep);
}

bool StructureSymmetryImp::Contains(const SymOp& op) const
{
    return std::ranges::any_of(itsOps, [&](const SymOp& mine)
    {
        const rvec3_t d=op.tau-mine.tau;
        return op.sigma==mine.sigma && SameLinearPart(op.W, mine.W, 1e-6) && norm(d-NearestTranslation(d))<1e-6;
    });
}

// An operation W on the positions is U = W^-T on k.  Time reversal takes k to -k: for one spin of a collinear calculation the bands are the same there.
Lattice_3D::IBZMesh StructureSymmetryImp::IrreducibleKPoints(const ivec3_t& N, const rvec3_t& shift) const
{
    RequireCrystal("IrreducibleKPoints");
    std::vector<rmat3_t> onK;
    auto add=[&](const rmat3_t& U) {if (std::ranges::none_of(onK, [&](const rmat3_t& have) {return SameLinearPart(have, U, 1e-9);})) onK.push_back(U);};
    for (const SymOp& op : itsOps)
    {
        if (op.sigma!=SpinAction::None) continue;
        const rmat3_t U=Transpose(Invert(op.W));
        add(U);
        add(-1.0*U);
    }
    return Lattice_3D::ReduceToIBZ(N, shift, onK);
}

std::shared_ptr<const SymmetryRelatedOrbitals> StructureSymmetryImp::RelatedOrbitals(const std::vector<SymmetryRelatedOrbitals::Block>& blocks) const
{
    RequireCrystal("RelatedOrbitals");
    return std::make_shared<SymmetryRelatedOrbitals>(itsOps, blocks);
}

std::shared_ptr<const SymmetryRelatedPairs> StructureSymmetryImp::RelatedPairs(const SeedList& functions, const rvec3_t& k, double tol) const
{
    RequireCrystal("RelatedPairs");
    return std::make_shared<SymmetryRelatedPairs>(itsOps, itsA, functions, k, tol);
}

//------------------------------------------------------------------------------------------------------------------------------------
// The points of a mesh.

// THE TEST THAT NOTHING IS MISSED costs no second search: the points related to one, times the operations that leave it in place, number the whole group, and a missing image makes the
// product smaller.  Only a failure looks up which operation it was.
Outcome<std::shared_ptr<const SymmetryRelatedPoints>,PointsMissed> StructureSymmetryImp::RelatedPoints(const std::vector<rvec3_t>& points, double tol) const
{
    using O=Outcome<std::shared_ptr<const SymmetryRelatedPoints>,PointsMissed>;
    if (!(tol>0.0)) throw std::invalid_argument("StructureSymmetry::RelatedPoints: the tolerance must be positive");
    Lattice_3D::Fold fold=Lattice_3D::FoldPoints(points, itsOps, tol, itsPeriodic);
    bool complete=true;
    for (size_t s=0; s<fold.Reps(); s++) complete = complete && fold.members[s].size()*fold.stab[s].size()==NumOps();
    if (!complete)
    {
        const std::vector<int> missed=Lattice_3D::CountUnmapped(points, itsOps, tol, itsPeriodic);
        for (size_t k=0; k<NumOps(); k++)
            if (missed[k]>0)
            {
                const rvec3_t t=itsOps[k].tau;
                std::ostringstream os;
                os<<"operation "<<k<<" (translation "<<t.x<<", "<<t.y<<", "<<t.z<<") takes "<<missed[k]<<" of the "<<points.size()<<" points to a place where there is none";
                return O::Fail({k, size_t(missed[k]), t, os.str()});
            }
        std::ostringstream os;
        os<<"StructureSymmetry::RelatedPoints: every point has its images, but some lie closer together than the tolerance "<<tol<<", so it is not clear which is which";
        throw std::logic_error(os.str());
    }
    std::vector<SymmetryRelatedPoints::Set> sets(fold.Reps());
    for (size_t s=0; s<sets.size(); s++) sets[s]={std::move(fold.members[s]), std::move(fold.stab[s])};
    std::vector<SymmetryRelatedPoints::Op> ops;
    for (size_t k=0; k<NumOps(); k++) ops.push_back({itsRotations[k], itsOps[k].sigma});
    return O::Ok(std::make_shared<const SymmetryRelatedPoints>(sets, std::move(ops)));
}

WeightedPoints StructureSymmetryImp::WithAllImages(const std::vector<rvec3_t>& points, const std::vector<double>& weights, double tol) const
{
    if (points.size()!=weights.size())
        throw std::invalid_argument("StructureSymmetry::WithAllImages: "+std::to_string(weights.size())+" weights for "+std::to_string(points.size())+" points");
    if (!(tol>0.0)) throw std::invalid_argument("StructureSymmetry::WithAllImages: the tolerance must be positive");
    auto wrap=[](double x) {const double r=x-std::floor(x); return r<1.0 ? r : 0.0;};
    auto home=[&](const rvec3_t& f) {return itsPeriodic ? rvec3_t(wrap(f.x), wrap(f.y), wrap(f.z)) : f;};
    const double share=1.0/double(NumOps());
    WeightedPoints all;
    PointIndex     index(tol, itsPeriodic);   // of all.points
    for (size_t i=0; i<points.size(); i++)
    {
        const rvec3_t p=home(points[i]);
        for (const SymOp& op : itsOps)
        {
            const rvec3_t image=home(op.W*p+op.tau);
            if (const long j=index.Find(image); j>=0) {all.weights[size_t(j)]+=share*weights[i]; continue;}
            index.Add(image);
            all.points .push_back(image);
            all.weights.push_back(share*weights[i]);
        }
    }
    return all;
}

//------------------------------------------------------------------------------------------------------------------------------------
// The functions of a molecule are written about the centre of its atoms, and so are the operations that they know.
std::string StructureSymmetryImp::WhyChanged(const Representation<double>& functions, const rsmat_t& M, double tol) const
{
    for (size_t k=0; k<NumOps(); k++)
    {
        const std::string which="operation "+std::to_string(k)+": ";
        const SymOp op= itsPeriodic ? itsOps[k] : SymOp{itsOps[k].W, rvec3_t(0,0,0), itsOps[k].sigma};
        try
        {
            const rmat_t image=functions.Image(op, M);
            double largest=0.0;
            for (size_t i=0; i<M.rows(); i++) for (size_t j=0; j<M.rows(); j++) largest=NanMax(largest, std::fabs(image(i,j)-M(i,j)));
            if (!(largest<=tol)) {std::ostringstream os; os<<which<<"it changes an element by "<<largest; return os.str();}
        }
        catch (const std::logic_error& e) {return which+"the functions do not know it ("+e.what()+")";}
    }
    return {};
}

//------------------------------------------------------------------------------------------------------------------------------------
std::vector<rmat3_t> StructureSymmetryImp::RotationsAbout(size_t atom) const
{
    std::vector<rmat3_t> R;
    for (size_t k=0; k<NumOps(); k++) if (ImageOf(k, atom)==atom) R.push_back(itsRotations[k]);
    return R;
}

double StructureSymmetryImp::LargestMiss(const std::vector<rvec3_t>& positions) const
{
    if (positions.size()!=NumAtoms())
        throw std::invalid_argument("SymmetricMoves::LargestMiss: "+std::to_string(positions.size())+" positions for "+std::to_string(NumAtoms())+" atoms");
    double worst=0.0;
    for (size_t k=0; k<NumOps(); k++)
        for (size_t a=0; a<NumAtoms(); a++)
        {
            const rvec3_t d=itsOps[k].W*positions[a]+itsOps[k].tau-positions[ImageOf(k, a)];
            worst=NanMax(worst, norm(itsA*(d-NearestTranslation(d))));
        }
    return worst;
}

void StructureSymmetryImp::Average(rvec3vec_t& perAtom) const
{
    if (perAtom.size()!=NumAtoms())
        throw std::invalid_argument("SymmetryRelatedAtoms::Average: "+std::to_string(perAtom.size())+" vectors for "+std::to_string(NumAtoms())+" atoms");
    rvec3vec_t sum(NumAtoms(), rvec3_t(0,0,0));
    for (size_t k=0; k<NumOps(); k++)
    {
        const rmat3_t Wt=Transpose(itsRotations[k]);
        for (size_t a=0; a<NumAtoms(); a++) sum[a]+=Wt*perAtom[ImageOf(k, a)];
    }
    const double inv=1.0/double(NumOps());
    for (size_t a=0; a<NumAtoms(); a++) perAtom[a]=inv*sum[a];
}

void StructureSymmetryImp::Average(rmat3_t& tensor) const
{
    rmat3_t sum(0,0,0, 0,0,0, 0,0,0);
    for (const rmat3_t& W : itsRotations) sum+=W*tensor*Transpose(W);
    tensor=(1.0/double(NumOps()))*sum;
}

//------------------------------------------------------------------------------------------------------------------------------------
// The moves: the average over a group is a projector, and what it keeps is what has the symmetry.

namespace
{

rhmat_t Zero(size_t n) {rhmat_t P(n); for (size_t i=0;i<n;++i) for (size_t j=i;j<n;++j) P(i,j)=0.0; return P;}

//! An orthonormal basis (columns) of what the average \a P over a group keeps.  The average of a group has the eigenvalues 0 and 1 alone; anything between says that the
//! operations are no group.  The margin is wide on purpose: a cell found symmetric within a loose tolerance is a little off, a missing operation is far off.
rmat_t Kept(const rhmat_t& P, const char* who)
{
    rvec_t w; rmat_t U;
    blazem::eigen(P, w, U);
    std::vector<size_t> ones;
    for (size_t e=0;e<w.size();++e)
    {
        if (!(std::fabs(w[e])<0.01 || std::fabs(w[e]-1.0)<0.01))
            throw std::logic_error(std::string(who)+": the operations are not a group of rotations and reflections (their average has the eigenvalue "+std::to_string(w[e])+")");
        if (w[e]>0.5) ones.push_back(e);
    }
    rmat_t K(P.rows(), ones.size());
    for (size_t c=0;c<ones.size();++c) for (size_t i=0;i<P.rows();++i) K(i,c)=U(i,ones[c]);
    return K;
}

//! An orthonormal basis of the symmetric 3x3 matrices: e_i e_iᵀ, and (e_i e_jᵀ + e_j e_iᵀ)/√2.
std::vector<rmat3_t> SymmetricBasis()
{
    const rmat3_t zero(0,0,0, 0,0,0, 0,0,0);
    std::vector<rmat3_t> B;
    for (int i=0;i<3;++i) { rmat3_t m=zero; m(i,i)=1.0; B.push_back(m); }
    for (int i=0;i<3;++i) for (int j=i+1;j<3;++j) { rmat3_t m=zero; m(i,j)=m(j,i)=1.0/std::sqrt(2.0); B.push_back(m); }
    return B;
}
double Dot(const rmat3_t& a, const rmat3_t& b) {double s=0; for (int i=0;i<3;++i) for (int j=0;j<3;++j) s+=a(i,j)*b(i,j); return s;}

} //anon

// An atom's own displacements u are those that the rotations which leave it in place keep; they are the free x, y, z of its Wyckoff position.  The related atoms follow:
// atom b moves by R_b u, with R_b the rotation from the representative to b, and 1/√m makes the column's length 1 for m related
rmat_t StructureSymmetryImp::Displacements() const
{
    const size_t N=NumAtoms();
    std::vector<rvec_t> columns;
    for (size_t a=0;a<N;++a)
    {
        if (RepresentativeOf(a)!=a) continue;
        std::vector<size_t> related;
        for (size_t b=a;b<N;++b) if (RepresentativeOf(b)==a) related.push_back(b);
        const std::vector<rmat3_t> about=RotationsAbout(a);
        rhmat_t P=Zero(3);
        for (const rmat3_t& R : about) for (size_t i=0;i<3;++i) for (size_t j=i;j<3;++j) P(i,j)+=0.5*(R(i,j)+R(j,i));
        for (size_t i=0;i<3;++i) for (size_t j=i;j<3;++j) P(i,j)/=double(about.size());
        const rmat_t U=Kept(P, "SymmetricMoves::Displacements");
        const double scale=1.0/std::sqrt(double(related.size()));
        for (size_t e=0;e<U.columns();++e)
        {
            const rvec3_t u(U(0,e), U(1,e), U(2,e));
            rvec_t col(3*N, 0.0);
            for (const size_t b : related)
            {
                const rvec3_t d=RotationFromRepresentative(b)*u;
                col[3*b]=scale*d.x; col[3*b+1]=scale*d.y; col[3*b+2]=scale*d.z;
            }
            columns.push_back(col);
        }
    }
    rmat_t J(3*N, columns.size());
    for (size_t c=0;c<columns.size();++c) for (size_t i=0;i<3*N;++i) J(i,c)=columns[c][i];
    // Orthonormal by construction, unless a rotation is not orthogonal: a cell that the operations do not keep.
    const rmat_t JtJ=blazem::trans(J)*J;
    for (size_t i=0;i<JtJ.rows();++i) for (size_t j=0;j<JtJ.columns();++j)
        if (!(std::fabs(JtJ(i,j)-(i==j ? 1.0 : 0.0))<=1e-8))
            throw std::logic_error("SymmetricMoves::Displacements: the operations do not keep the shape of the cell (the displacements are not orthonormal, off by "
                                   +std::to_string(JtJ(i,j)-(i==j))+")");
    return J;
}

// The average of E -> R E Rᵀ over the group, as a 6x6 matrix on the symmetric matrices.
std::vector<rmat3_t> StructureSymmetryImp::Strains() const
{
    const std::vector<rmat3_t> B=SymmetricBasis();
    rhmat_t P=Zero(6);
    for (const rmat3_t& R : itsRotations)
        for (size_t n=0;n<6;++n)
        {
            const rmat3_t moved=R*B[n]*Transpose(R);
            for (size_t m=0;m<=n;++m) P(m,n)+=Dot(B[m], moved)/double(NumOps());
        }
    const rmat_t U=Kept(P, "SymmetricMoves::Strains");
    std::vector<rmat3_t> strains;
    for (size_t e=0;e<U.columns();++e)
    {
        rmat3_t E(0,0,0, 0,0,0, 0,0,0);
        for (size_t m=0;m<6;++m) E+=U(m,e)*B[m];
        strains.push_back(E);
    }
    return strains;
}

//------------------------------------------------------------------------------------------------------------------------------------
// The whole group.

std::string StructureSymmetryImp::PointGroupName() const
{
    if (itsLinear) return itsLinear->twoEqualEnds ? "D∞h" : "C∞v";
    std::vector<rmat3_t> distinct;   // a cell that is not primitive has each rotation several times, and in a slightly distorted one they are a little off
    for (const rmat3_t& R : itsRotations)
        if (std::ranges::none_of(distinct, [&](const rmat3_t& have) {return SameLinearPart(have, R, 1e-2);})) distinct.push_back(R);
    return Molecule::SchoenfliesSymbol(distinct);
}

GroupPtr StructureSymmetryImp::MakeGroup(const GroupTolerance& tol) const
{
    if (itsPeriodic) return CrystalGroup(itsOps, itsA, tol);
    if (itsLinear)   return itsLinear->twoEqualEnds ? SymmetricLineGroup(itsLinear->centre, itsLinear->axis, tol) : LineRotationGroup(itsLinear->centre, itsLinear->axis, tol);
    return FiniteGroup(itsOps, tol, PointGroupName());
}

StructureSymmetryPtr StructureSymmetryImp::WithMoments(const std::vector<int>& moments) const
{
    if (std::ranges::all_of(moments, [](int m) {return m==0;})) return std::make_shared<StructureSymmetryImp>(*this);
    StructureSymmetryImp marked(*this);
    std::vector<size_t> keep;
    for (size_t k=0; k<NumOps(); k++)
    {
        bool keeps=true, reverses=true;
        for (size_t a=0; a<NumAtoms(); a++)
        {
            const int there=moments[ImageOf(k,a)];
            keeps    = keeps    && there== moments[a];
            reverses = reverses && there==-moments[a];
        }
        if (reverses) marked.itsOps[k].sigma=SpinAction::Flip;
        if (keeps || reverses) keep.push_back(k);
    }
    auto magnetic=marked.Subgroup(keep);
    if (!magnetic) throw std::logic_error("StructureSymmetry::Detect: the operations that keep or reverse all moments are no group: "+magnetic.Error());
    return magnetic.TakeValue();
}

namespace
{
//! An operation \a op about \a centre as one on Cartesian positions.
SymOp About(const SymOp& op, const rvec3_t& centre) {return {op.W, centre-op.W*centre, op.sigma};}

std::shared_ptr<StructureSymmetryImp> MoleculeUnder(std::vector<SymOp> aboutCentre, const rvec3_t& centre)
{
    for (SymOp& op : aboutCentre) op=About(op, centre);
    return std::make_shared<StructureSymmetryImp>(rmat3_t(), false, aboutCentre);
}

void RequireSensible(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    if (species.size()!=positions.size())
        throw std::invalid_argument("StructureSymmetry::Detect: "+std::to_string(species.size())+" species for "+std::to_string(positions.size())+" atoms");
    if (!(tol>0.0)) throw std::invalid_argument("StructureSymmetry::Detect: the tolerance must be positive");
}

//! \brief Calls \a attempt with \a tol, then with half of it, and so on, until it gives a symmetry; null when it gives none down to rounding.
//!
//! WHY: near a symmetric geometry the operations accepted one at a time need not close, for each moves a displaced atom by up to the tolerance and a product by up to twice that.
//! MnO AFM-II with one Mn moved by 1e-4 to 3e-4 bohr gave 16 to 20 operations of a group of 12 or 24 (2026-11-29), and every solid's build comes through here.  An exact geometry
//! closes at the first attempt.
StructureSymmetryPtr HalvingTheTolerance(double tol, const std::function<StructureSymmetryPtr(double)>& attempt)
{
    for (double t=tol; ; t*=0.5)
    {
        if (StructureSymmetryPtr found=attempt(t)) return found;
        if (t<kExactTolerance.length) return nullptr;
    }
}
} //anon

StructureSymmetryPtr StructureSymmetryImp::WithAxisOrder(int n) const
{
    if (!itsLinear) throw std::logic_error("StructureSymmetry::WithAxisOrder: only the whole group of a linear molecule has turns by any angle, and this is "+PointGroupName());
    auto turned=MoleculeUnder(Molecule::LinearPointGroup(itsLinear->axis, n, itsLinear->twoEqualEnds), itsLinear->centre);
    if (const std::string why=turned->Search(itsLinear->species, itsLinear->positions, itsLinear->tol); !why.empty()) throw std::logic_error("StructureSymmetry::WithAxisOrder: "+why);
    return turned;
}

StructureSymmetryPtr StructureSymmetry::Detect(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, double tol, const std::vector<int>& moments)
{
    RequireSensible(species, fractional, tol);
    if (!moments.empty() && moments.size()!=species.size())
        throw std::invalid_argument("StructureSymmetry::Detect: "+std::to_string(moments.size())+" moments for "+std::to_string(species.size())+" atoms");
    double longest=1.0;
    for (int j=0;j<3;j++) longest=std::max(longest, norm(rvec3_t(A(0,j), A(1,j), A(2,j))));
    const GroupTolerance same{.length=tol, .angle=tol/longest};   // an error in an angle moves a point one cell edge away by that edge times the error
    std::string why;
    const StructureSymmetryPtr found=HalvingTheTolerance(tol, [&](double t) -> StructureSymmetryPtr
    {
        const std::vector<SymOp> ops=Lattice_3D::DetectSpaceGroup(A, species, fractional, t);
        // That the operations are a group is not enough: a translation that is nearly the lattice's passes there for one of the lattice's.  They must also move the ATOMS as a
        // group does.  An atom that lands within t along each lattice vector misses by at most 3t.
        if (const auto group=DetectedCrystalGroup(ops, A, same); !group) {why=group.Error(); return nullptr;}
        const auto all=std::make_shared<StructureSymmetryImp>(A, true, ops);
        why=all->Search(species, fractional, 4.0*tol);
        return why.empty() ? all->WithMoments(moments) : nullptr;
    });
    if (!found) throw std::logic_error("StructureSymmetry::Detect: the operations are not a group even at the exact tolerance: "+why);
    return found;
}

StructureSymmetryPtr StructureSymmetry::Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    RequireSensible(species, positions, tol);
    if (positions.empty()) throw std::invalid_argument("StructureSymmetry::Detect: a molecule without atoms has every operation there is");
    std::vector<Molecule::SymPoint> pts;
    for (size_t a=0; a<positions.size(); a++) pts.push_back({species[a], positions[a]});
    const rvec3_t centre=Molecule::Centroid(pts);
    // An operation is accepted when each atom's image is within the tolerance of an atom.  Its exact form maps the symmetric places onto each other, and image and atom may both
    // be off theirs by the tolerance.
    const double miss=2.0*tol;
    std::string why;
    auto fits=[&](const std::vector<SymOp>& aboutCentre)
    {
        auto symmetry=MoleculeUnder(aboutCentre, centre);
        why=symmetry->Search(species, positions, miss);
        return why.empty() ? symmetry : nullptr;
    };
    if (positions.size()==1) return fits(Molecule::LinearPointGroup(rvec3_t(0,0,1), 2, true));
    const StructureSymmetryPtr found=HalvingTheTolerance(tol, [&](double t) -> StructureSymmetryPtr
    {
        if (const std::optional<rvec3_t> axis=Molecule::DetectLine(pts, centre, t))
        {
            const bool twoEqualEnds=Molecule::IsSymmetryOf(Molecule::Op::Inversion(), pts, centre, t);
            const auto symmetry=fits(Molecule::LinearPointGroup(*axis, 2, twoEqualEnds));
            if (symmetry) symmetry->IsLinear({centre, *axis, twoEqualEnds, species, positions, miss});
            return symmetry;
        }
        const std::vector<SymOp> group=Molecule::DetectPointGroup(pts, centre, t);
        if (group.empty()) {why="the axes and mirror planes found generate no group"; return nullptr;}
        return fits(group);
    });
    if (found) return found;
    // A ring of more equal atoms than the search has room for: the part of its group that sorts the orbitals.
    return Molecule::SortingGroup::Detect(species, positions, tol).Symmetry();
}

static StructureSymmetry::Detected Searched(std::shared_ptr<StructureSymmetryImp> symmetry, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    std::string why=symmetry->Search(species, positions, tol);
    return why.empty() ? StructureSymmetry::Detected::Ok(std::move(symmetry)) : StructureSymmetry::Detected::Fail(std::move(why));
}

StructureSymmetry::Detected StructureSymmetry::Detect(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional,
                                                      const std::vector<SymOp>& ops, double tol)
{
    return Searched(std::make_shared<StructureSymmetryImp>(A, true, ops), species, fractional, tol);
}

StructureSymmetry::Detected StructureSymmetry::Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, const std::vector<SymOp>& ops, double tol)
{
    return Searched(std::make_shared<StructureSymmetryImp>(rmat3_t(), false, ops), species, positions, tol);
}

} //namespace
