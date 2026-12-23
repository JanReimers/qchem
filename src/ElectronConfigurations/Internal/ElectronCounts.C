// File:  ElectronConfigurations/ElectronCounts.C  Simple structure that store electron configuration counts for each l state.
//! \file ElectronConfigurations/Internal/ElectronCounts.C
//! \brief Simple structure that store electron configuration counts for each l state.
//! \ingroup qcElConfig
export module qchem.ElectronConfiguration.ElectronCounts;
export import qchem.Symmetry.Spin;

namespace qchem {

export const int LMax=3;

export struct ElCounts
{
    ElCounts() : N{0,0,0,0}, Nf{0,0,0,0},Nv{0,0,0,0},Nu{0,0,0,0} {};
    void DebugCheck() const; //Check self consistency
    int GetNv(int l, Spin s) const;

    int N [LMax+1]; //Total N[l]
    int Nf[LMax+1]; //Full NLManifold or core, N[l]
    int Nv[LMax+1]; //Valance NLManifold N[l].  He is considered to have no valance electrons ... all are core.
    int Nu[LMax+1]; //# of unpaired electrons for a given l.
};


export struct ElCounts_l
{
    int N;  //# Total electrons for a given l
    int Nu; //# of un paired electrons (for a given l)
    int GetN(Spin s) const;
};

} // namespace qchem