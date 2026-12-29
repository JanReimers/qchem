// File: Spin.C  The spin quantum number -- the innermost QN of the orbital-QN hierarchy.

//! \brief qchem.Symmetry.Spin: the spin channel of an orbital, and the choice between one channel and two.
//! \ingroup qcSymmetry
//!
//! A calculation either gives the two spins their own orbitals (\c Up and \c Down, one electron per orbital) or makes both share one set (\c None, two electrons
//! per orbital).  \c SpinGroup is that choice, and \c SpinIrreps the channels it gives.
//!
//! \anchor SymmetrySpin_usage
//! \par Usage
//! \include Symmetry/examples/Spin.C
export module qchem.Symmetry.Spin;
import std.compat;
export import qchem.Types;

export namespace qchem
{
    //! \brief A spin channel: up, down, or \c None, where one orbital holds an electron of each spin.
    enum class Spin {Down,None,Up};
    inline bool   IsPolarized  (Spin s) {return !(s==Spin::None);}          //!< true unless \c None
    inline int    GetDegeneracy(Spin s) {return IsPolarized(s) ? 1 : 2;}    //!< 1 per polarized channel, 2 for \c None
    inline size_t SequenceIndex(Spin s) {return static_cast<size_t>(s);}    //!< ordering key (Down<None<Up)
    //! The arrow of a channel: "↑", "↓", or a blank for \c None, so that columns line up.
    constexpr std::string_view SpinLabel(Spin s)
    {
        switch (s)
        {
            case Spin::Up:   return "↑";
            case Spin::Down: return "↓";
            case Spin::None: return " ";
        }
        throw std::logic_error("SpinLabel: not a Spin value");
    }

    //! \brief Which spin channels a calculation has.
    //!
    //! | value | channels | electrons per orbital |
    //! |---|---|---|
    //! | \c UnPolarized | \c None | 2 |
    //! | \c Polarized | \c Up and \c Down | 1 |
    //!
    //! In the language of groups it says how much of the rotations of the spin a calculation is held to: all of them, or only those about one axis.  So it is chosen like
    //! any other symmetry, by an argument, and there is one class of wave function and one of density for both.  Moments that point in several directions, and spin-orbit
    //! coupling, are not covered.
    enum class SpinGroup {UnPolarized, Polarized};

    //! The channels of a calculation, in the order in which every density holds them.
    inline std::vector<Spin> SpinIrreps(SpinGroup g)
    {
        return g==SpinGroup::Polarized ? std::vector<Spin>{Spin::Up, Spin::Down} : std::vector<Spin>{Spin::None};
    }
}
