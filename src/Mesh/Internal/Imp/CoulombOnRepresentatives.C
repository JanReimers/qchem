// File: Mesh/Internal/Imp/CoulombOnRepresentatives.C  A point Coulomb operator on one point of each set of related points: spread the charge, solve, read back.
//
// The design is at MakeCoulombOnRepresentatives (qchem.Mesh.CoulombOperator).  This unit is the decorator's body, private to qcMesh.
module qchem.Mesh.CoulombOperator;
import std.compat;

namespace qchem::qcMesh
{

namespace
{

class CoulombOnRepresentatives : public virtual CoulombOperator
{
public:
    CoulombOnRepresentatives(std::unique_ptr<CoulombOperator> full, const rvec_t& weights, const std::vector<size_t>& representativeOf, const ChannelAverage& average)
        : itsFull(std::move(full)), itsW(weights), itsSet(representativeOf.size())
    {
        for (size_t g=0; g<representativeOf.size(); g++) if (representativeOf[g]==g) {itsSet[g]=itsReps.size(); itsReps.push_back(g);}
        for (size_t g=0; g<representativeOf.size(); g++) itsSet[g]=itsSet[representativeOf[g]];
        itsWo=rvec_t(itsReps.size(), 0.0);
        for (size_t g=0; g<itsSet.size(); g++) itsWo[itsSet[g]]+=itsW[g];
        itsOnReps=itsFull->MakeOnRepresentatives(itsReps, average);
    }

    //! \copydoc CoulombOperator::Potential
    //! \a Q is one charge per representative, \f$Q_o=W_o\rho_o\f$; the answer is the potential at each representative.
    //! The full operator's own route on the representatives when it has one (\c MakeOnRepresentatives), else spread, solve, read back.
    rvec_t Potential(const rvec_t& Q) const override
    {
        if (itsOnReps) return itsOnReps->Potential(Q);
        const rvec_t v=itsFull->Potential(Spread(Q));
        rvec_t vo(itsReps.size());
        for (size_t o=0; o<itsReps.size(); o++) vo[o]=v[itsReps[o]];
        return vo;
    }
    bool       CanPullbackSelfRepulsion() const override {return itsFull->CanPullbackSelfRepulsion();}
    //! \copydoc CoulombOperator::MakeSelfRepulsionPullback
    //! On the full charges: \f$q^TdKq\f$ of the full mesh, which is what the representatives' \f$Q^TdK_oQ\f$ stands for.
    rvec3vec_t MakeSelfRepulsionPullback(const rvec_t& Q) const override {return itsFull->MakeSelfRepulsionPullback(Spread(Q));}

private:
    //! The full mesh's charges of an invariant density: \f$q_g=w_g\,Q_o/W_o\f$ for every member g of set o.
    rvec_t Spread(const rvec_t& Q) const
    {
        if (Q.size()!=itsWo.size())
            throw std::invalid_argument("qcMesh::CoulombOnRepresentatives: "+std::to_string(Q.size())+" charges for "+std::to_string(itsWo.size())
                                        +" representatives");
        rvec_t rho(Q.size());
        for (size_t o=0; o<Q.size(); o++) rho[o]= itsWo[o]==0.0 ? 0.0 : Q[o]/itsWo[o];
        rvec_t q(itsSet.size());
        for (size_t g=0; g<q.size(); g++) q[g]=rho[itsSet[g]]*itsW[g];
        return q;
    }

    std::unique_ptr<CoulombOperator> itsFull;
    std::unique_ptr<CoulombOperator> itsOnReps;   //!< \c itsFull's route on the representatives; null = spread, solve, read back
    rvec_t              itsW;      //!< the full mesh's weights
    std::vector<size_t> itsSet;    //!< per point of the full mesh, the number of its set
    std::vector<size_t> itsReps;   //!< per set, the point that represents it, in ascending order
    rvec_t              itsWo;     //!< per set, the sum of its weights
};

} //anonymous namespace

std::unique_ptr<CoulombOperator> MakeCoulombOnRepresentatives(std::unique_ptr<CoulombOperator> full, const Mesh& mesh, std::vector<size_t> representativeOf,
                                                              const ChannelAverage& average)
{
    if (!full) throw std::logic_error("qcMesh::MakeCoulombOnRepresentatives: no operator on the full mesh");
    if (representativeOf.size()!=mesh.size())
        throw std::invalid_argument("qcMesh::MakeCoulombOnRepresentatives: "+std::to_string(representativeOf.size())+" entries for a mesh of "+std::to_string(mesh.size())+" points");
    for (size_t r : representativeOf)
        if (r>=representativeOf.size() || representativeOf[r]!=r)
            throw std::invalid_argument("qcMesh::MakeCoulombOnRepresentatives: point "+std::to_string(r)+" represents others but not itself");
    return std::make_unique<CoulombOnRepresentatives>(std::move(full), mesh.Weights(), representativeOf, average);
}

} //namespace
