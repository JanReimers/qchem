// File: Symmetry/Imp/SymmetryRelatedAtoms.C  The search for each atom's image, and the averages over the group.
module qchem.Symmetry.SymmetryRelatedAtoms;
import std.compat;
import qchem.Vector3D;   // norm
import qchem.NanMax;     // a NaN miss must not read as zero

namespace qchem::Symmetry
{

SymmetryRelatedAtoms::SymmetryRelatedAtoms(const rmat3_t& A, bool periodic, const std::vector<SymOp>& ops)
    : itsA(A), itsPeriodic(periodic), itsOps(ops)
{
    if (ops.empty()) throw std::invalid_argument("SymmetryRelatedAtoms: no operations (the identity alone is the group without symmetry)");
    const rmat3_t Ainv=Invert(A);
    for (const SymOp& op : ops) itsRotations.push_back(periodic ? A*op.W*Ainv : op.W);
}

SymmetryRelatedAtoms::Found SymmetryRelatedAtoms::Find(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional,
                                                       const std::vector<SymOp>& ops, double tol)
{
    return Search(SymmetryRelatedAtoms(A, true, ops), species, fractional, tol);
}

SymmetryRelatedAtoms::Found SymmetryRelatedAtoms::Find(const std::vector<int>& species, const std::vector<rvec3_t>& positions, const std::vector<SymOp>& ops, double tol)
{
    return Search(SymmetryRelatedAtoms(rmat3_t(), false, ops), species, positions, tol);
}

rvec3_t SymmetryRelatedAtoms::NearestTranslation(const rvec3_t& d) const
{
    return itsPeriodic ? rvec3_t(std::round(d.x), std::round(d.y), std::round(d.z)) : rvec3_t(0,0,0);
}

SymmetryRelatedAtoms::Found SymmetryRelatedAtoms::Search(SymmetryRelatedAtoms found, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol)
{
    const size_t N=positions.size(), nops=found.itsOps.size();
    if (species.size()!=N)
        throw std::invalid_argument("SymmetryRelatedAtoms: "+std::to_string(species.size())+" species for "+std::to_string(N)+" atoms");
    if (!(tol>0.0)) throw std::invalid_argument("SymmetryRelatedAtoms: the tolerance must be positive");
    const size_t none=N;
    auto atomName=[&](size_t a) {return "atom "+std::to_string(a)+" (species "+std::to_string(species[a])+")";};

    found.itsImage.assign(nops, std::vector<size_t>(N));
    found.itsShift.assign(nops, std::vector<ivec3_t>(N));
    for (size_t k=0; k<nops; k++)
    {
        std::vector<size_t> source(N, none);   // the atom that landed on each atom
        for (size_t a=0; a<N; a++)
        {
            const rvec3_t image=found.itsOps[k].W*positions[a]+found.itsOps[k].tau;
            double nearest=std::numeric_limits<double>::infinity();
            size_t b=none;
            for (size_t c=0; c<N; c++)
            {
                if (species[c]!=species[a]) continue;
                const rvec3_t d=image-positions[c];
                if (const double miss=norm(found.itsA*(d-found.NearestTranslation(d))); miss<nearest) {nearest=miss; b=c;}
            }
            if (b==none || nearest>tol)
            {
                std::ostringstream os;
                os<<"operation "<<k<<" takes "<<atomName(a)<<" to a place "<<nearest<<" bohr from the nearest atom of its species (tolerance "<<tol<<" bohr)";
                return Found::Fail(os.str());
            }
            if (source[b]!=none)
                return Found::Fail("operation "+std::to_string(k)+" takes "+atomName(source[b])+" and "+atomName(a)+" both to atom "+std::to_string(b));
            source[b]=a;
            const rvec3_t n=found.NearestTranslation(image-positions[b]);
            found.itsImage[k][a]=b;
            found.itsShift[k][a]=ivec3_t(int(n.x), int(n.y), int(n.z));
        }
    }

    // THE ORBITS.  In a group, every operation takes the representative to an atom of its orbit, and each atom of the orbit is reached equally often.
    found.itsRepresentative      .assign(N, none);
    found.itsOpFromRepresentative.assign(N, 0);
    for (size_t r=0; r<N; r++)
    {
        if (found.itsRepresentative[r]!=none) continue;
        std::vector<size_t> reached(N, 0);
        bool isGroup=true;
        for (size_t k=0; k<nops; k++)
        {
            const size_t b=found.itsImage[k][r];
            if (reached[b]++>0) continue;
            isGroup = isGroup && found.itsRepresentative[b]==none;   // else b belongs to an orbit that does not reach back to r
            found.itsRepresentative      [b]=r;
            found.itsOpFromRepresentative[b]=k;
        }
        for (size_t n : reached) isGroup = isGroup && (n==0 || n==reached[r]);   // without the identity, r itself may never be reached: 0 against the others' n
        if (!isGroup) return Found::Fail("the operations are not a group: they do not take "+atomName(r)+" and the atoms related to it into each other equally often");
    }
    return Found::Ok(std::move(found));
}

std::vector<rmat3_t> SymmetryRelatedAtoms::RotationsAbout(size_t atom) const
{
    std::vector<rmat3_t> R;
    for (size_t k=0; k<NumOps(); k++) if (ImageOf(k, atom)==atom) R.push_back(itsRotations[k]);
    return R;
}

double SymmetryRelatedAtoms::LargestMiss(const std::vector<rvec3_t>& positions) const
{
    if (positions.size()!=NumAtoms())
        throw std::invalid_argument("SymmetryRelatedAtoms::LargestMiss: "+std::to_string(positions.size())+" positions for "+std::to_string(NumAtoms())+" atoms");
    double worst=0.0;
    for (size_t k=0; k<NumOps(); k++)
        for (size_t a=0; a<NumAtoms(); a++)
        {
            const rvec3_t d=itsOps[k].W*positions[a]+itsOps[k].tau-positions[ImageOf(k, a)];
            worst=NanMax(worst, norm(itsA*(d-NearestTranslation(d))));
        }
    return worst;
}

void SymmetryRelatedAtoms::Average(rvec3vec_t& perAtom) const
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

void SymmetryRelatedAtoms::Average(rmat3_t& tensor) const
{
    rmat3_t sum(0,0,0, 0,0,0, 0,0,0);
    for (const rmat3_t& W : itsRotations) sum+=W*tensor*Transpose(W);
    tensor=(1.0/double(NumOps()))*sum;
}

} //namespace
