// File: ElectronConfigurations/StatedIrrep_EC.C  Occupations STATED per irrep and spin, held through the SCF.
//! \file ElectronConfigurations/StatedIrrep_EC.C
//! \brief Occupations STATED per irrep and spin, held through the SCF.
//! \ingroup qcElConfig
export module qchem.ElectronConfiguration.StatedIrrep;
import std.compat;
export import qchem.ElectronConfiguration;

namespace qchem {

//! \brief OCCUPATIONS STATED PER IRREP AND SPIN (user ruling 2026-12-17, "(A) build both keys, for all kinds"): each block is filled at the
//! count the deck states for its irrep label, and NEVER re-ranked across irreps.  The Si atom-in-box triplet is why: its integer p pair
//! has no aufbau fixed point (the empty p lies 2.5 mHa below the occupied two), so a ranked fill can only hop between irreps.
//!
//! A block is matched by its spatial LABEL -- the one the level table prints (a molecule's Mulliken "B3u").  An unstated label holds no
//! electrons.  The default partition (one reservoir per block, prescribed counts) is the hold: the fill takes \c GetN as is, the seed too.
//! The policy layer checks the labels exist and the counts add up; this class only answers.
export class StatedIrrep_EC : public virtual ElectronConfiguration
{
public:
    struct Count { int up=0, down=0; };
    //! \a counts: per spatial label.  An UNPOLARIZED block (Spin::None) takes up + down.
    explicit StatedIrrep_EC(std::map<std::string,Count> counts);
    virtual int    GetN(const Irrep&) const;
    virtual syms_t GetIrreps() const;
    virtual void   Display() const;
private:
    std::map<std::string,Count> itsCounts;
};

//! \brief THE SAME HELD FILL, keyed by the BLOCKS themselves -- the kind whose configuration DEFINES its blocks (the radial atom: one block
//! per l, or per (l, m set), built from \c GetIrreps).  Each stated block holds its (up, down) count; \c GetIrreps lists exactly them.
export class StatedBlocks_EC : public virtual ElectronConfiguration
{
public:
    struct Block { sym_t sym; int up=0, down=0; };
    explicit StatedBlocks_EC(std::vector<Block> blocks);
    virtual int    GetN(const Irrep&) const;
    virtual syms_t GetIrreps() const;
    virtual void   Display() const;
private:
    std::vector<Block> itsBlocks;
};

} // namespace qchem
