// File: Block.C  A block of basis functions with the same radial function.
//! \file BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Internal/Block.C
//! \brief A block of basis functions with the same radial function.
//! \ingroup qcGaussian_BS
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Block;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.Streamable;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{

//-----------------------------------------------------------------------
//
//  This class or structure represents a group of basis functions
//  with differing polarizations and the same radial part.
//
class Block
    : public virtual Streamable
{
public:
    Block(                         );
    Block(GaussianRF*               );
    Block(const Block&);
    ~Block(); //g++ 15.2 BUG Compiler generated, or inline destructor does instance std::vector templates destructor.

    void Add(const Polarization& p)
    {
        itsPols.push_back(p);
    }
    size_t  size() const
    {
        return itsPols.size();
    }
    size_t LMax() const;

    virtual std::ostream&       Write  (std::ostream&) const;
    virtual Block* Clone  (             ) const;
    virtual Block* Clone  (const rvec3_t& ) const;

    GaussianRF*           itsRadial; //Common radial function.
    std::vector<Polarization> itsPols;   //All polarizations for this block.
};

} //namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD

