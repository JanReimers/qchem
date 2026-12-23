// File: EnergyLevel.C  Energy level with degeneracy and orbital list.
//! \file Orbitals/EnergyLevel.C
//! \brief Energy level with degeneracy and orbital list.
//! \ingroup qcOrbitals
export module qchem.EnergyLevel;
import std.compat;
export import qchem.Symmetry.Orbital;
export import qchem.Orbitals;

export namespace qchem::Orbitals
{

struct EnergyLevel
{
    EnergyLevel(const Orbital* o);
    EnergyLevel(const EnergyLevel&);
    //! A level built from its VALUES (no \c Orbital behind it) -- for the level-table row tests (D10).
    EnergyLevel(double _e, double _occ, int _degen, const Orbital_QNs& _qns) : e(_e), occ(_occ), degen(_degen), qns(_qns) {}

    void merge(const EnergyLevel&);
    void Report(std::ostream&) const;
    
    double         e,occ;
    int            degen;
    Orbital_QNs    qns;
  
};

class EnergyLevels
{
    typedef std::multimap<double,EnergyLevel> el_t;
    typedef std::map<Orbital_QNs,EnergyLevel> oel_t;
    typedef el_t::const_iterator const_iterator;
public:
    void insert(const EnergyLevel& el)
    {
        itsELevels.insert(std::make_pair(el.e,el));
        itsQNLevels.insert(std::make_pair(el.qns,el));
    }
    void clear() 
    {
        itsELevels.clear();
        itsQNLevels.clear();
    }
    void merge(const EnergyLevels& els);
    void merge(const EnergyLevels& els, double tol);
    const EnergyLevel& find(const Orbital_QNs&) const;
    //! Safe lookup: the level for these QNs, or nullptr if absent (find() asserts/UB-in-Release on a miss).
    const EnergyLevel* FindOrNull(const Orbital_QNs& oqns) const
    {
        auto i=itsQNLevels.find(oqns);
        return i==itsQNLevels.end() ? nullptr : &i->second;
    }

    const_iterator begin() const {return itsELevels.begin();}
    const_iterator end  () const {return itsELevels.end  ();}
    size_t         size () const {return itsELevels.size ();}
    void Report(std::ostream&) const;

private:

     el_t  itsELevels;
     oel_t itsQNLevels; //All levels indexed by QNs.
};

} //namespace