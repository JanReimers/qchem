// File: AD/Jet.C  A value and its first derivatives, held only for the variables it depends on.
//
// It was qchem.PositionJet in qcMath until 2026-12-27; its clients are the basis functions as functions of their centres (qchem.BasisSet.CentreJets).

//! \brief qchem.AD.Jet: `AD::Jet<T>`, a value and its first derivatives, carried together through arithmetic.
//! \ingroup qcAD
//!
//! A jet of a function \f$f(\mathbf{x}_1,\mathbf{x}_2,\dots,\mathbf{x}_n)\f$ is the list
//! \f[ \mathrm{Jet}(f)=\left[\,f,\;\frac{\partial f}{\partial\mathbf{x}_1},\;\frac{\partial f}{\partial\mathbf{x}_2},\;\dots,\;\frac{\partial f}{\partial\mathbf{x}_n}\right]. \f]
//! Here each variable \f$\mathbf{x}_i\f$ is a 3-vector, for example the position of an atom, so each derivative is one too.
//!
//! \par The arithmetic is Rall's algebra
//! The rules for the derivatives are built into the operators:
//! \f[ [u,u']+[v,v']=[u+v,\;u'+v'],\qquad [u,u']\,[v,v']=[uv,\;u'v+uv'],\qquad h([u,u'])=[h(u),\;h'(u)\,u']. \f]
//! Write a formula with jets where it had numbers, start from the variables themselves (\c Coordinate), and the derivatives come out exact, without finite differences.
//! This is the Rall algebra of Barton and Nackman, *Scientific and Engineering C++*; other names for it are dual numbers and forward-mode automatic differentiation.
//!
//! \par It is sparse
//! A jet stores a derivative only for the variables it depends on.  A function of two positions in a cluster of a thousand keeps two 3-vectors, not a thousand.
//!
//! \par Jet or Enzyme?
//! Enzyme, the compiler plugin behind \ref ADEnzyme_usage "qchem.AD.Enzyme", differentiates code that is written for plain numbers, and is fast when one result depends on very many
//! variables.  A jet needs no plugin.  It suits many results that each depend on a few variables, such as basis functions as functions of their atoms' positions.
//!
//! \tparam T the number type, \c double or \c dcmplx.
//!
//! \anchor ADJet_usage
//! \par Usage
//! \include AD/examples/Jet.C
export module qchem.AD.Jet;
import std.compat;
export import qchem.Vector3D;

export namespace qchem::AD
{

//! \brief A value and its derivatives with respect to some of many 3-vector variables: see \ref ADJet_usage "qchem.AD.Jet".
template <class T> class Jet
{
public:
    //! One variable's part of the differential: the index \a i and \f$\partial f/\partial\mathbf{x}_i\f$.
    struct Entry { size_t i; Vector3D<T> d; };

    Jet() = default;                                           //!< zero, with no derivatives
    explicit Jet(T v) : itsValue(v) {}                         //!< a constant: no derivatives
    //! The value \a v with one derivative, \a d with respect to \f$\mathbf{x}_i\f$.
    Jet(T v, size_t i, const Vector3D<T>& d) : itsValue(v) {if (d.x!=T(0) || d.y!=T(0) || d.z!=T(0)) itsD.push_back({i,d});}
    //! The independent variable itself: component \a axis (0, 1, 2 for x, y, z) of \f$\mathbf{x}_i\f$, at the value \a v.  Its derivative with
    //! respect to \f$\mathbf{x}_i\f$ is the unit vector along that axis.  Throws on another \a axis.
    static Jet Coordinate(size_t i, int axis, T v)
    {
        if (axis<0 || axis>2) throw std::invalid_argument("Jet::Coordinate: axis is 0, 1 or 2");
        return Jet(v, i, Vector3D<T>(axis==0, axis==1, axis==2));
    }

    T Value() const {return itsValue;}   //!< \f$f\f$
    //! The derivatives held, sorted by \c i, each \c i once.
    const std::vector<Entry>& Derivatives() const [[clang::lifetimebound]] {return itsD;}
    //! \f$\partial f/\partial\mathbf{x}_i\f$: exactly zero for a variable the jet does not depend on.
    Vector3D<T> D(size_t i) const
    {
        auto it=std::lower_bound(itsD.begin(), itsD.end(), i, [](const Entry& e, size_t k){return e.i<k;});
        return (it!=itsD.end() && it->i==i) ? it->d : Vector3D<T>(0,0,0);
    }

    //! \f$\mathbf{F}_i\mathrel{+}=a\,\partial f/\partial\mathbf{x}_i\f$ for every variable the jet depends on.  Throws when \a F is too short for one of them.
    void AddWeightedTo(std::vector<Vector3D<T>>& F, T a) const
    {
        if (!itsD.empty() && itsD.back().i>=F.size())   // sorted, so the last is the largest: checked first, and F is untouched when this throws
            throw std::out_of_range("Jet::AddWeightedTo: variable "+std::to_string(itsD.back().i)+" is past an array of "+std::to_string(F.size()));
        for (const Entry& e : itsD) F[e.i]+=a*e.d;
    }

    Jet& operator+=(const Jet& b) {Merge(b, T(1), T(1)); itsValue+=b.itsValue; return *this;}
    Jet& operator-=(const Jet& b) {Merge(b, T(1), T(-1)); itsValue-=b.itsValue; return *this;}
    Jet& operator*=(const Jet& b) {Merge(b, b.itsValue, itsValue); itsValue*=b.itsValue; return *this;}   // (uv)' = u'v + uv'
    Jet& operator*=(T s) {itsValue*=s; for (Entry& e : itsD) e.d*=s; return *this;}
    Jet& operator/=(T s) {return *this*=(T(1)/s);}
    Jet& operator+=(T s) {itsValue+=s; return *this;}
    Jet& operator-=(T s) {itsValue-=s; return *this;}

    friend Jet operator+(Jet a, const Jet& b) {return a+=b;}
    friend Jet operator-(Jet a, const Jet& b) {return a-=b;}
    friend Jet operator*(Jet a, const Jet& b) {return a*=b;}
    friend Jet operator/(const Jet& a, const Jet& b) {return a*Reciprocal(b);}
    friend Jet operator*(Jet a, T s) {return a*=s;}
    friend Jet operator*(T s, Jet a) {return a*=s;}
    friend Jet operator/(Jet a, T s) {return a/=s;}
    friend Jet operator+(Jet a, T s) {return a+=s;}
    friend Jet operator-(Jet a, T s) {return a-=s;}
    friend Jet operator-(Jet a) {return a*=T(-1);}
    friend Jet operator+(T s, Jet a) {return a+=s;}
    friend Jet operator-(T s, Jet a) {a*=T(-1); return a+=s;}

    //! The chain rule through a function \f$h\f$ of one variable: the jet of \f$h(x)\f$, given \a hx \f$=h(x)\f$ and \a dhx \f$=h'(x)\f$.
    friend Jet Chain(Jet x, T hx, T dhx)
    {
        for (Entry& e : x.itsD) e.d*=dhx;
        x.itsValue=hx;
        return x;
    }
    //! \f$1/x\f$.
    friend Jet Reciprocal(const Jet& x) {return Chain(x, T(1)/x.itsValue, -T(1)/(x.itsValue*x.itsValue));}
    //! \f$e^x\f$.
    friend Jet exp (const Jet& x) {const T e=std::exp(x.itsValue); return Chain(x, e, e);}
    //! \f$\sqrt x\f$.
    friend Jet sqrt(const Jet& x) {const T s=std::sqrt(x.itsValue); return Chain(x, s, T(0.5)/s);}

private:
    // this ← sa this + sb b on the derivatives: a merge of the two sorted lists.
    void Merge(const Jet& b, T sa, T sb)
    {
        std::vector<Entry> out;
        out.reserve(itsD.size()+b.itsD.size());
        size_t i=0, j=0;
        while (i<itsD.size() || j<b.itsD.size())
        {
            if (j==b.itsD.size() || (i<itsD.size() && itsD[i].i<b.itsD[j].i)) { out.push_back({itsD[i].i, sa*itsD[i].d}); ++i; }
            else if (i==itsD.size() || b.itsD[j].i<itsD[i].i)            { out.push_back({b.itsD[j].i, sb*b.itsD[j].d}); ++j; }
            else { out.push_back({itsD[i].i, sa*itsD[i].d+sb*b.itsD[j].d}); ++i; ++j; }
        }
        itsD=std::move(out);
    }

    T                  itsValue{};
    std::vector<Entry> itsD;   // sorted by i, each i once
};

} // namespace qchem::AD
