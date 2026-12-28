// File: Hamiltonian/Internal/Imp/PWTerms_PP_Forces.C  The plane-wave PP terms' forces: the STRUCTURE-FACTOR Hellmann-Feynman term
// (doc/GeometryOptimizationPlan.md §13.2; lane B 2026-11-08).  Its own TU so the force work stays out of Imp/PWTerms_PP.C and the term
// files lane S's sprint edits.
//
// Each of Ven_PP_Short / Ven_PP_Long / Ven_PP_NonLocal is STATIC and LINEAR in D, E = Tr(D V) (+ the G = 0 alignment N·α, which a fixed
// D and a fixed cell leave constant), so ∂E/∂τ_a = Tr(D ∂V/∂τ_a): each block's from its Orbital_PP_IBS pullback (the basis owns the
// structure factor), summed by the density walk.  A real TRIM block inside a complex run is walked through the term's tStatic_PC<double>
// face, the same body on the real scalar; a basis whose pullback refuses (GPW, a Bloch Gaussian) is a MissingdE_dR() entry.
module qchem.Hamiltonian.Internal.PWTerms;
import std.compat;
import qchem.ChargeDensity;
import qchem.BasisSet.Orbital_PP_IBS;
import qchem.Structure;

namespace qchem::Hamiltonian
{

namespace
{
template <class U> const BasisSet::Orbital_PP_IBS<U>* PP(const tobs_t<U>* b) {return dynamic_cast<const BasisSet::Orbital_PP_IBS<U>*>(b);}
//! Empty when every block, a real TRIM one included, can give \a can; else why not, prefixed by \a who.
template <class Can> std::string Missing(const tbs_t<dcmplx>* bs, const char* who, const char* what, Can&& can)
{
    if (!bs) return std::string(who)+": no basis to differentiate";
    std::string why;
    ForEachBlock(bs, [&](const auto* b)
    {
        const auto* pp=PP(b);
        if (why.empty() && (!pp || !can(*pp))) why=std::string(who)+": the basis block "+b->Name()+" gives no "+what;
    });
    return why;
}
rvec3vec_t Value(const Outcome<rvec3vec_t,AutoDiff::NoGradient>& r, const char* who)
{
    if (!r) throw std::logic_error(std::string(who)+"::Pullback: "+r.Error().why+" (MissingdE_dR() names it before a force is asked)");
    return *r;
}
void Subtract(rvec3vec_t& F, const rvec3vec_t& g, const char* who)
{
    if (g.size()!=F.size()) throw std::logic_error(std::string(who)+"::AddForces: the pullback and the force array differ in atom count");
    for (size_t A=0;A<F.size();A++) F[A]-=g[A];
}
template <class U> const BasisSet::Orbital_PP_IBS<U>& Need(const tobs_t<U>* b, const char* who)
{
    const auto* pp=PP(b);
    if (!pp) throw std::logic_error(std::string(who)+"::Pullback: the block has no species-field face");
    return *pp;
}
} // namespace

std::string Ven_PP_Short::MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure*) const
{return Missing(bs, "Ven_PP_Short", "species-field pullback", [&](const auto& pp){return pp.CanPullbackSpeciesField(*itsLocal, BasisSet::FieldRange::Short);});}
std::string Ven_PP_Long::MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure*) const
{return Missing(bs, "Ven_PP_Long", "species-field pullback", [&](const auto& pp){return pp.CanPullbackSpeciesField(*itsLocal, BasisSet::FieldRange::Long);});}
std::string Ven_PP_NonLocal::MissingdE_dR(const tbs_t<dcmplx>* bs, const Structure*) const
{return Missing(bs, "Ven_PP_NonLocal", "projector pullback", [&](const auto& pp){return pp.CanPullbackProjectors(*itsSep);});}

// Each Pullback overload (the Bloch block, and a real TRIM block inside a complex run) is the same body on its own scalar.
rvec3vec_t Ven_PP_Short::Pullback(const cobs_t* bs, const Spin&, const BasisSet::PairWeights& w, const Structure*) const
{return Value(Need(bs,"Ven_PP_Short").MakeSpeciesFieldPullback(&*theStructure, *itsLocal, BasisSet::FieldRange::Short, nullptr, w), "Ven_PP_Short");}
rvec3vec_t Ven_PP_Short::Pullback(const robs_t* bs, const Spin&, const BasisSet::PairWeights& w, const Structure*) const
{return Value(Need(bs,"Ven_PP_Short").MakeSpeciesFieldPullback(&*theStructure, *itsLocal, BasisSet::FieldRange::Short, nullptr, w), "Ven_PP_Short");}
rvec3vec_t Ven_PP_Long::Pullback(const cobs_t* bs, const Spin&, const BasisSet::PairWeights& w, const Structure*) const
{return Value(Need(bs,"Ven_PP_Long").MakeSpeciesFieldPullback(&*theStructure, *itsLocal, BasisSet::FieldRange::Long, itsRaster.get(), w), "Ven_PP_Long");}
rvec3vec_t Ven_PP_Long::Pullback(const robs_t* bs, const Spin&, const BasisSet::PairWeights& w, const Structure*) const
{return Value(Need(bs,"Ven_PP_Long").MakeSpeciesFieldPullback(&*theStructure, *itsLocal, BasisSet::FieldRange::Long, itsRaster.get(), w), "Ven_PP_Long");}
rvec3vec_t Ven_PP_NonLocal::Pullback(const cobs_t* bs, const Spin&, const BasisSet::PairWeights& w, const Structure*) const
{return Value(Need(bs,"Ven_PP_NonLocal").MakeProjectorPullback(&*theStructure, *itsSep, LentMatrix<dcmplx>(w.Lend(), "Ven_PP_NonLocal")), "Ven_PP_NonLocal");}
rvec3vec_t Ven_PP_NonLocal::Pullback(const robs_t* bs, const Spin&, const BasisSet::PairWeights& w, const Structure*) const
{return Value(Need(bs,"Ven_PP_NonLocal").MakeProjectorPullback(&*theStructure, *itsSep, LentMatrix<double>(w.Lend(), "Ven_PP_NonLocal")), "Ven_PP_NonLocal");}

void Ven_PP_Short::AddForces   (rvec3vec_t& F, const cDM_CD* D, const Structure* st) const {Subtract(F, D->DM_Pullback(this, st), "Ven_PP_Short");}
void Ven_PP_Long::AddForces    (rvec3vec_t& F, const cDM_CD* D, const Structure* st) const {Subtract(F, D->DM_Pullback(this, st), "Ven_PP_Long");}
void Ven_PP_NonLocal::AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const {Subtract(F, D->DM_Pullback(this, st), "Ven_PP_NonLocal");}

} // namespace qchem::Hamiltonian
