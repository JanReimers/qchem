// File: BasisSet/Gaussian/Point/Readers/Gaussian94.C  Reader for Gaussian-94 formatted basis-set files.
//! \file BasisSet/Gaussian/Point/Readers/Gaussian94.C
//! \brief Reader for Gaussian-94 formatted basis-set files.
//! \ingroup qcGaussian_BS
export module qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import std.compat;
import qchem.BasisSet.Gaussian.Point.Reader;

export namespace qchem::BasisSet::Gaussian
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD
//------------------------------------------------------------------
//
//  Read in radial functions from a Gaussian 94 basis set file.
//  Maximimum number of angular momenta sharing one basis function
//

class Gaussian94Reader
    : public Reader
{
public:
    Gaussian94Reader(std::string filename);
    virtual ~Gaussian94Reader();

    virtual GaussianRF*  ReadNext(const Site&) ;
    virtual void             FindAtom(const Site&) ;
    virtual std::vector<int> GetLs   () const
    {
        return itsLs;
    }


private:
    int  ReadLs();
    void TopOfFile();
    GaussianRF* ReadPrimative( int maxL, const Site&);
    GaussianRF* ReadContracted(int nCont, int maxL, const Site&);

    std::string    itsFilename;   //!< named by every error this reader throws
    std::ifstream  itsStream;
    std::vector<int> itsLs;
};

} //namespace qchem::BasisSet::Gaussian

