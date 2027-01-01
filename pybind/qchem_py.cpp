// File: pybind/qchem_py.cpp
//
// Pure nanobind layer: includes ONLY the flat C ABI (qcb_api.h) -- no qchem modules, so nanobind's textual std
// headers never clash with module GMFs.  Allocates owned NumPy arrays and lets the C++ bridge fill them.
//
// THREADING: the SCF runs with the GIL RELEASED (so a GUI worker thread does not freeze the window); the step
// trampoline re-acquires it only to call the Python callable.  A Python exception raised by that callable is
// held in the sink, later steps are skipped, and it is re-raised once the SCF returns.
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/ndarray.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include "qcb_api.h"

namespace nb = nanobind;

// The sink the bridge streams to: the Python callable, plus the first error it raised.
struct qcb_sink
{
    nb::object                      fn;
    std::optional<nb::python_error> error;
};

namespace {

//! on_iteration(iteration, energy, cells): cells is a list of (title, value | None, text, tolerance | None, "log" | "linear"),
//! one per console column in display order -- generic, so a column the lib adds needs no change here.  An exception the
//! callable raises STOPS the SCF (the GUI's Stop button raises one) and is re-raised to the caller once the solve unwinds.
int step_trampoline(qcb_sink* s, const qcb_row* r)
{
    nb::gil_scoped_acquire gil;
    if (s->error) return 1;
    try
    {
        nb::list cells;
        for (int k = 0; k < r->ncells; ++k)
        {
            const qcb_cell& c = r->cells[k];
            cells.append(nb::make_tuple(nb::str(c.title), c.hasValue ? nb::object(nb::float_(c.value)) : nb::none(), nb::str(c.text),
                                        c.hasTolerance ? nb::object(nb::float_(c.tolerance)) : nb::none(),
                                        c.logScale ? "log" : "linear"));
        }
        s->fn(r->iteration, r->energy, cells);
        return 0;
    }
    catch (nb::python_error& e) { s->error.emplace(std::move(e)); }
    return 1;
}

// A NumPy array of the given shape, backed by a heap buffer it owns.
nb::ndarray<nb::numpy, double> make_array(std::initializer_list<size_t> shape)
{
    size_t total = 1; for (size_t s : shape) total *= s;
    double* buf = new double[total];
    nb::capsule owner(buf, [](void* p) noexcept { delete[] static_cast<double*>(p); });
    return nb::ndarray<nb::numpy, double>(buf, shape, owner);
}

nb::dict grid_dict(const char* key, nb::ndarray<nb::numpy, double> arr, const double* o, const double* s)
{
    nb::dict d; d[key] = arr;
    d["origin"]  = nb::make_tuple(o[0], o[1], o[2]);
    d["spacing"] = nb::make_tuple(s[0], s[1], s[2]);
    return d;
}

constexpr int errlen = 1024;

//! A NaN from Python would pass silently through the library's sums (its trap sees one MADE or compared, not one handed in): refused by name.
void check_number(const char* what, double x)
{
    if (std::isnan(x)) throw std::invalid_argument(std::string(what) + " is NaN: state a number");
}
void check_numbers(const char* what, const std::vector<double>& v)
{
    for (size_t i = 0; i < v.size(); ++i) check_number((std::string(what) + "[" + std::to_string(i) + "]").c_str(), v[i]);
}

//! A stated Cartesian box is three counts, a corner and three steps.
void check_box(const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing)
{
    if (n.size() != 3 || origin.size() != 3 || spacing.size() != 3)
        throw std::invalid_argument("n, origin and spacing are three numbers each (the box's points and its corner and steps, bohr)");
    check_numbers("origin", origin);
    check_numbers("spacing", spacing);
}
//! A field on a stated box through one C call `fill(out, err)` (run without the GIL): {'values', 'origin', 'spacing'}, or a
//! RuntimeError with the library's reason.
template <class Fill> nb::dict box_call(const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing, Fill fill)
{
    check_box(n, origin, spacing);
    auto arr = make_array({size_t(n[0]), size_t(n[1]), size_t(n[2])});
    char err[errlen] = {0};
    int ok;
    { nb::gil_scoped_release nogil; ok = fill(arr.data(), err); }
    if (!ok) throw std::runtime_error(err);
    return grid_dict("values", arr, origin.data(), spacing.data());
}
//! A band density's window and spin channel, by name, as the C API's codes.
std::pair<int, int> band_codes(const std::string& window, const std::string& spin)
{
    const int kind = window == "bands" ? 0 : window == "energies" ? 1 : window == "vbm" ? 2 : window == "cbm" ? 3 : -1;
    const int ch   = spin == "total" ? 0 : spin == "up" ? 1 : spin == "down" ? 2 : spin == "moment" ? 3 : -1;
    if (kind < 0) throw std::invalid_argument("window is 'bands', 'energies', 'vbm' or 'cbm', not '" + window + "'");
    if (ch < 0)   throw std::invalid_argument("spin is 'total', 'up', 'down' or 'moment', not '" + spin + "'");
    return {kind, ch};
}

//! A saved state the facade REFUSED to restart from (kind, basis, electrons, blocks, or an unreadable file): a value the caller acts
//! on (a fresh run, or another state), raised as qchem_py.RestartRefused (a RuntimeError).
struct RestartRefused : std::runtime_error { using std::runtime_error::runtime_error; };
//! A molecule's SETUP the library REFUSED (MoleculeSetup::Admit's SetupRefusal: an unstated basis, one that does not cover an
//! element, a route the code does not realize): the options are wrong, the caller fixes them.  Raised as qchem_py.SetupRefused (a
//! ValueError, as the throwing door's std::invalid_argument was), its text "setup refused (policy <name>): <reason>".
struct SetupRefused : std::invalid_argument { using std::invalid_argument::invalid_argument; };
//! The bridge's trap record as the Python exception qchem_py.InvalidOperation (a RuntimeError) with `what`, `run` and `log` set;
//! nothing when the call did not trap.
void raise_trap(const qcb_trap& t, const char* err)
{
    if (!t.hit) return;
    nb::object type = nb::module_::import_("qchem_py").attr("InvalidOperation");
    nb::object e    = type(nb::str(err));
    e.attr("what") = nb::str(t.what);
    e.attr("run")  = nb::str(t.run);
    e.attr("log")  = nb::str(t.log);
    PyErr_SetObject(type.ptr(), e.ptr());
    throw nb::python_error();
}
//! The bridge's *refused code -> its exception (0: a failure, a RuntimeError).
[[noreturn]] void raise_refusal(int refused, const char* err)
{
    if (refused == 2) throw SetupRefused(err);
    if (refused)      throw RestartRefused(err);
    throw std::runtime_error(err);
}

//! A bridge call that writes JSON text (length-returning, sized by a first call with outlen 0) -> the Python object.
template <class F> nb::object json_call(F&& f)
{
    std::string out(size_t(f(nullptr, 0)) + 1, '\0');
    out.resize(size_t(f(out.data(), int(out.size()))));
    return nb::module_::import_("json").attr("loads")(nb::str(out.c_str(), out.size()));
}

//! A levels call for either door: the list, or RuntimeError with the facade's reason (no converged state yet).
template <class F> nb::object levels_call(F&& f)
{
    nb::object j = json_call(std::forward<F>(f));
    if (nb::isinstance<nb::dict>(j)) throw std::runtime_error(nb::cast<std::string>(j["error"]));
    return j;
}

} // namespace

// The Python-facing owner of one bridge handle.
//! The Python-facing thread scope (qcb_threads): opened on __enter__, closed on __exit__ (or when collected).
class Threads
{
public:
    Threads(int openmp, int blas) : itsOpenMP(openmp), itsBlas(blas) {}
    Threads(const Threads&)            = delete;
    Threads& operator=(const Threads&) = delete;
    void Open()  { if (!h) h = std::shared_ptr<qcb_threads>(qcb_threads_open(itsOpenMP, itsBlas), qcb_threads_close); }
    void Close() { h.reset(); }
private:
    int itsOpenMP, itsBlas;
    std::shared_ptr<qcb_threads> h;   //!< open while held; the deleter closes the scope (user 2026-11-12: "When in doubt use shared_ptr")
};

//! A molecule's per-site net charges: none (every site neutral) or one per site.
static void CheckNetCharges(const std::vector<double>& q, size_t nat)
{
    if (!q.empty() && q.size()!=nat)
        throw std::invalid_argument("net_charges: one value per site ("+std::to_string(nat)+"), or none; got "+std::to_string(q.size()));
    check_numbers("net_charges", q);
}

//! A run-control command's NAME as qcb_post's kind ("stop" | "save_and_stop" | "checkpoint"); ValueError on any other.
static int post_kind(const std::string& kind)
{
    if (kind == "stop")          return 0;
    if (kind == "save_and_stop") return 1;
    if (kind == "checkpoint")    return 2;
    throw nb::value_error(("unknown run-control command '" + kind + "' (stop | save_and_stop | checkpoint)").c_str());
}

class Calculator
{
public:
    Calculator(const std::vector<int>& Z, const std::vector<double>& pos, const std::string& basis,
               const std::string& model, bool symmetry, bool polarized, int multiplicity, int maxIter, const std::string& pp,
               const std::string& accelerator, int meshRadial, int meshAngular, double relaxStart, double relaxMax,
               int diisDepth, double diisSVTol, double diisEngageFD, bool mom, int momStart, double relaxMin,
               double ladderSwitchAt, double gateFD, double gateDrho, double gateDE, double gateDFD,
               const std::string& mixer, double smearingkT, const std::string& restartFrom, bool buildOnly,
               const std::string& basisFile, const std::string& seed, const std::string& angular,
               const std::vector<double>& netCharges, const std::string& options, nb::object onIteration)
    {
        if (pos.size() != 3*Z.size()) throw std::invalid_argument("positions must be flat 3N (bohr)");
        CheckNetCharges(netCharges, Z.size());
        check_numbers("positions", pos);
        for (const auto& [name, x] : {std::pair{"relax_start", relaxStart}, {"relax_max", relaxMax}, {"relax_min", relaxMin}, {"diis_sv_tol", diisSVTol},
                                      {"diis_engage_fd", diisEngageFD}, {"ladder_switch_at", ladderSwitchAt}, {"gate_fd", gateFD}, {"gate_drho", gateDrho},
                                      {"gate_de", gateDE}, {"gate_dfd", gateDFD}, {"smearing_kT", smearingkT}})
            check_number(name, x);
        const qcb_request req{Z.data(), int(Z.size()), pos.data(), basis.c_str(), model.c_str(), pp.c_str(),
                              accelerator.c_str(), symmetry ? 1 : 0, polarized ? 1 : 0, multiplicity, maxIter,
                              meshRadial, meshAngular, relaxStart, relaxMax, diisDepth, diisSVTol, diisEngageFD,
                              mom ? 1 : 0, momStart, relaxMin, ladderSwitchAt,
                              gateFD, gateDrho, gateDE, gateDFD, mixer.c_str(), smearingkT, basisFile.c_str(),
                              seed.c_str(), angular.c_str(), netCharges.empty() ? nullptr : netCharges.data(), options.c_str()};
        qcb_sink sink{onIteration, std::nullopt};
        const bool stream = !onIteration.is_none();
        char err[errlen] = {0};
        const auto trap = std::make_unique<qcb_trap>();
        int refused = 0;
        {
            nb::gil_scoped_release nogil;
            h = qcb_start(&req, restartFrom.c_str(), buildOnly ? 1 : 0, stream ? step_trampoline : nullptr, stream ? &sink : nullptr, &refused, trap.get(), err, errlen);
        }
        if (sink.error) { if (h) qcb_free(h); h = nullptr; throw std::move(*sink.error); }
        raise_trap(*trap, err);
        if (!h) raise_refusal(refused, err);
    }
    //! THE RADIAL ATOM (qcb_start_atom): Z, net charge, and the options as JSON in the deck's spelling.
    static Calculator* Atom(int Z, int charge, const std::string& optionsJson, const std::string& restartFrom, bool buildOnly,
                            nb::object onIteration)
    {
        qcb_sink sink{onIteration, std::nullopt};
        const bool stream = !onIteration.is_none();
        char err[errlen] = {0};
        const auto trap = std::make_unique<qcb_trap>();
        int refused = 0;
        qcb_calc* h;
        {
            nb::gil_scoped_release nogil;
            h = qcb_start_atom(Z, charge, optionsJson.c_str(), restartFrom.c_str(), buildOnly ? 1 : 0, stream ? step_trampoline : nullptr,
                               stream ? &sink : nullptr, &refused, trap.get(), err, errlen);
        }
        if (sink.error) { if (h) qcb_free(h); throw std::move(*sink.error); }
        raise_trap(*trap, err);
        if (!h) raise_refusal(refused, err);
        return new Calculator(h);
    }
    ~Calculator() { qcb_free(h); }
    Calculator(const Calculator&)            = delete;
    Calculator& operator=(const Calculator&) = delete;

    //! Re-run the SCF from the seed, calling on_iteration(iter, E, cells) live; then, with \a saveTo, save the state there inside the
    //! same report run.  Returns converged (failure() says why not).
    bool RunSCF(nb::object onIteration, int maxIter, const std::string& saveTo)
    {
        qcb_sink sink{onIteration, std::nullopt};
        char err[errlen] = {0};
        const auto trap = std::make_unique<qcb_trap>();
        int rc;
        {
            nb::gil_scoped_release nogil;
            rc = qcb_converge(h, maxIter, saveTo.c_str(), step_trampoline, &sink, trap.get(), err, errlen);
        }
        if (sink.error) throw std::move(*sink.error);
        raise_trap(*trap, err);
        if (rc < 0) throw std::runtime_error(err);
        return rc == 1;
    }

    //! Why the last SCF did not converge (the facade's SCFFailure as one line); None when it converged.
    nb::object Failure() const
    {
        char out[errlen] = {0};
        return qcb_failure(h, out, errlen) ? nb::object(nb::str(out)) : nb::none();
    }
    //! Post a run-control command to the RUNNING run_scf (qcb_post): safe from another thread while run_scf runs on its own.
    void Post(const std::string& kind, const std::string& path)
    {
        char err[errlen] = {0};
        if (qcb_post(h, post_kind(kind), path.c_str(), err, errlen) < 0) throw std::runtime_error(err);
    }

    nb::object JudgeState(const std::string& path) const
    {
        return json_call([&](char* out, int n){ nb::gil_scoped_release nogil; return qcb_judge_state(h, path.c_str(), out, n); });
    }
    nb::object RestartedFrom() const { return json_call([&](char* out, int n){ return qcb_restarted_from(h, out, n); }); }

    double TotalEnergy() const { return qcb_energy(h); }
    bool   Converged()   const { return qcb_converged(h) == 1; }
    int    Iterations()  const { return qcb_iterations(h); }

    nb::dict Structure() const
    {
        const int nat = qcb_natoms(h);
        std::vector<int> Z(nat); std::vector<double> xyz(3*nat);
        qcb_atoms(h, Z.data(), xyz.data());
        nb::dict d; d["numbers"] = Z; d["positions"] = xyz; return d;
    }

    //! Every level, lowest first (the structure-neutral Calculation::MakeLevels): [{"e","occ","spin","k","weight","label"}].
    nb::object Levels() const { return levels_call([&](char* out, int n){ return qcb_levels(h, out, n); }); }

    nb::dict Density(int n, double pad) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n)});
        double o[3], s[3];
        qcb_density(h, n, pad, arr.data(), o, s);
        return grid_dict("values", arr, o, s);
    }

    //! The current iterate's density (spin: its m(r)); see qcb_iterate_density for WHEN it may be called.
    nb::dict IterateDensity(int n, double pad, bool spin) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n)});
        double o[3], s[3];
        char err[errlen] = {0};
        int ok;
        { nb::gil_scoped_release nogil; ok = qcb_iterate_density(h, spin ? 1 : 0, n, pad, arr.data(), o, s, err, errlen); }
        if (!ok) throw std::runtime_error(err);
        return grid_dict("values", arr, o, s);
    }

    nb::dict SpinDensity(int n, double pad) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n)});
        double o[3], s[3];
        qcb_spin_density(h, n, pad, arr.data(), o, s);
        return grid_dict("values", arr, o, s);
    }

    nb::dict Orbital(int index, int n, double pad) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n)});
        double o[3], s[3];
        if (!qcb_orbital(h, index, n, pad, arr.data(), o, s))
            throw std::out_of_range("orbital index " + std::to_string(index) + " is not a level, or this calculation draws no 3-D orbital "
                                    "of its own (a radial atom's orbital is radial: atomic_orbital(index, m) draws its partners)");
        nb::dict d = grid_dict("values", arr, o, s);
        d["signed"] = true;
        return d;
    }

    //! A radial atom's level `index` as its m partner in 3-D (qcb_atom_orbital).
    nb::dict AtomicOrbital(int index, int m, int n, double pad) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n)});
        double o[3], s[3];
        char err[errlen] = {0};
        int ok;
        { nb::gil_scoped_release nogil; ok = qcb_atom_orbital(h, index, m, n, pad, arr.data(), o, s, err, errlen); }
        if (!ok) throw std::runtime_error(err);
        nb::dict d = grid_dict("values", arr, o, s);
        d["signed"] = true;
        return d;
    }
    //! A radial atom's level `index`: (l, [m partners]), or None for another kind or an index out of range.
    nb::object LevelPartners(int index) const
    {
        int l = -1, ms[7];
        const int n = qcb_level_partners(h, index, &l, ms, 7);
        if (n < 0) return nb::none();
        nb::list m;
        for (int i = 0; i < n; i++) m.append(ms[i]);
        return nb::make_tuple(l, m);
    }

    nb::dict Gradient(int n, double pad) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n), 3});
        double o[3], s[3];
        qcb_gradient(h, n, pad, arr.data(), o, s);
        return grid_dict("vectors", arr, o, s);
    }

private:
    explicit Calculator(qcb_calc* c) : h(c) {}
    qcb_calc* h = nullptr;
};

// The Python-facing owner of one basis what-if table (deck::MakeBasisContractions): built once from a deck, queried per kept-shell set.
class BasisContractions
{
public:
    explicit BasisContractions(const std::string& deckJson)
    {
        char err[errlen] = {0};
        {
            nb::gil_scoped_release nogil;
            h = qcb_contractions_make(deckJson.c_str(), err, errlen);
        }
        if (!h) throw std::runtime_error(err);
    }
    ~BasisContractions() { qcb_contractions_free(h); }
    BasisContractions(const BasisContractions&)            = delete;
    BasisContractions& operator=(const BasisContractions&) = delete;
    std::string Query(const std::string& req)
    {
        int n;
        { nb::gil_scoped_release nogil; n = qcb_contractions_query(h, req.c_str(), nullptr, 0); }
        std::string out(size_t(n) + 1, '\0');
        out.resize(size_t(qcb_contractions_query(h, nullptr, out.data(), int(out.size()))));
        return out;
    }
private:
    qcb_contractions* h = nullptr;
};

// The Python-facing owner of one periodic calculation, built from a deck (qchem::deck::Prepare).
class SolidRun
{
public:
    explicit SolidRun(const std::string& deckJson)
    {
        char err[errlen] = {0};
        const auto trap = std::make_unique<qcb_trap>();
        {
            nb::gil_scoped_release nogil;
            h = qcb_solid_make(deckJson.c_str(), trap.get(), err, errlen);
        }
        raise_trap(*trap, err);
        if (!h) throw std::runtime_error(err);
    }
    ~SolidRun() { qcb_solid_free(h); }
    SolidRun(const SolidRun&)            = delete;
    SolidRun& operator=(const SolidRun&) = delete;

    //! Converge the deck's schedule, calling on_iteration(iter, E, cells) live.  Returns converged (failure() says why not).
    bool Converge(nb::object onIteration)
    {
        qcb_sink sink{onIteration, std::nullopt};
        const bool stream = !onIteration.is_none();
        char err[errlen] = {0};
        const auto trap = std::make_unique<qcb_trap>();
        int rc;
        {
            nb::gil_scoped_release nogil;
            rc = qcb_solid_converge(h, stream ? step_trampoline : nullptr, stream ? &sink : nullptr, trap.get(), err, errlen);
        }
        if (sink.error) throw std::move(*sink.error);
        raise_trap(*trap, err);
        if (rc < 0) throw std::runtime_error(err);
        return rc == 1;
    }

    nb::object Failure() const
    {
        char out[errlen] = {0};
        return qcb_solid_failure(h, out, errlen) ? nb::object(nb::str(out)) : nb::none();
    }
    //! As Calculator.post, for the running converge (qcb_solid_post).
    void Post(const std::string& kind, const std::string& path)
    {
        char err[errlen] = {0};
        if (qcb_solid_post(h, post_kind(kind), path.c_str(), err, errlen) < 0) throw std::runtime_error(err);
    }
    //! None unless the last SCF converged.
    nb::object TotalEnergy() const
    {
        double e = 0.0;
        return qcb_solid_energy(h, &e) ? nb::object(nb::float_(e)) : nb::none();
    }
    int Iterations() const { return qcb_solid_iterations(h); }
    nb::object JudgeState(const std::string& path) const
    {
        return json_call([&](char* out, int n){ nb::gil_scoped_release nogil; return qcb_solid_judge_state(h, path.c_str(), out, n); });
    }
    nb::object RestartedFrom() const { return json_call([&](char* out, int n){ return qcb_solid_restarted_from(h, out, n); }); }
    nb::object Levels() const { return levels_call([&](char* out, int n){ return qcb_solid_levels(h, out, n); }); }
    //! The crystal's density (spin: m(r)) on a stated Cartesian box; iterate: the current iterate's (from the row callback only).
    nb::dict Field(const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing, bool spin, bool iterate) const
    {
        check_box(n, origin, spacing);
        auto arr = make_array({size_t(n[0]), size_t(n[1]), size_t(n[2])});
        char err[errlen] = {0};
        int ok;
        { nb::gil_scoped_release nogil; ok = qcb_solid_field(h, spin ? 1 : 0, iterate ? 1 : 0, n.data(), origin.data(), spacing.data(), arr.data(), err, errlen); }
        if (!ok) throw std::runtime_error(err);
        return grid_dict("values", arr, origin.data(), spacing.data());
    }
    //! A level's field on a stated box (qcb_solid_level_field): |psi|^2 over its degenerate set, or (signed) the real orbital at Γ / a TRIM.
    nb::dict LevelField(int index, const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing, bool sign) const
    {
        return box_call(n, origin, spacing, [&](double* out, char* err){ return qcb_solid_level_field(h, index, sign ? 1 : 0, n.data(), origin.data(),
                                                                                                          spacing.data(), out, err, errlen); });
    }
    //! A band density on a stated box (qcb_solid_band_density): window "bands" | "energies" | "vbm" | "cbm", spin "total" | "up" | "down" | "moment".
    nb::dict BandDensity(const std::string& window, const std::vector<int>& n, const std::vector<double>& origin,
                         const std::vector<double>& spacing, double lo, double hi, const std::string& spin) const
    {
        const auto [kind, ch] = band_codes(window, spin);
        check_number("lo", lo); check_number("hi", hi);
        return box_call(n, origin, spacing, [&](double* out, char* err){ return qcb_solid_band_density(h, kind, lo, hi, ch, n.data(), origin.data(),
                                                                                                           spacing.data(), out, err, errlen); });
    }
    //! The bands along a path (qcb_solid_bands): a dict of NumPy arrays, the corner ticks and each channel's edges.
    nb::dict Bands(const std::vector<std::vector<double>>& corners, const std::vector<std::string>& labels, int pointsPerSegment, int numBands,
                   const std::vector<int>& breaks) const
    {
        if (corners.size()<2) throw std::invalid_argument("bands: at least 2 corners");
        if (!labels.empty() && labels.size()!=corners.size()) throw std::invalid_argument("bands: one label per corner, or none");
        if (pointsPerSegment<1 || numBands<1) throw std::invalid_argument("bands: points_per_segment >= 1 and num_bands >= 1");
        std::vector<double> flat;
        for (const auto& c : corners)
        {
            if (c.size()!=3) throw std::invalid_argument("bands: each corner is 3 fractional reciprocal coordinates");
            flat.insert(flat.end(), c.begin(), c.end());
        }
        check_numbers("corners", flat);
        std::vector<int> brk;
        for (int b : breaks)
        {
            if (b<0 || size_t(b)+1>=corners.size()) throw std::invalid_argument("bands: a break must lie between two corners");
            if (std::find(brk.begin(), brk.end(), b)==brk.end()) brk.push_back(b);
        }
        const size_t np=1+(corners.size()-1-brk.size())*size_t(pointsPerSegment)+brk.size(), nb=size_t(numBands);
        std::vector<double> k(3*np), dist(np), up(np*nb), down(np*nb), edges(12);
        int nBands=0, polarized=0, ok=0;
        char err[errlen] = {0};
        { nb::gil_scoped_release nogil;
          ok = qcb_solid_bands(h, int(corners.size()), flat.data(), pointsPerSegment, int(brk.size()), brk.data(), numBands, k.data(), dist.data(),
                               up.data(), down.data(), edges.data(), &nBands, &polarized, err, errlen); }
        if (!ok) throw std::runtime_error(err);
        auto K = make_array({np, 3});
        auto D = make_array({np});
        for (size_t i=0;i<3*np;i++) K.data()[i]=k[i];
        for (size_t i=0;i<np;i++)   D.data()[i]=dist[i];
        auto channel=[&](const std::vector<double>& v)
        {
            auto A = make_array({np, size_t(nBands)});
            for (size_t p=0;p<np;p++) for (size_t j=0;j<size_t(nBands);j++) A.data()[p*size_t(nBands)+j]=v[p*nb+j];
            return A;
        };
        auto edgeDict=[&](int c)
        {
            nb::dict e;
            e["gapped"] = edges[6*c]!=0.0;
            e["vbm"]    = edges[6*c+1]==0.0 ? nb::none() : nb::cast(edges[6*c+2]);
            e["cbm"]    = edges[6*c+3]==0.0 ? nb::none() : nb::cast(edges[6*c+4]);
            e["e_fermi"]= edges[6*c+5];
            return e;
        };
        // The ticks, by the facade's own rule (SolidCalculation::MakeBands): corner 0 at point 0; after a JUMP the next corner is the next
        // point and joins the previous tick as "A|B"; else it is pointsPerSegment points on, a tick of its own.
        std::vector<std::pair<size_t,std::string>> tk;
        size_t at=0;
        auto lab=[&](size_t c){ return labels.empty() ? std::string() : labels[c]; };
        tk.push_back({0, lab(0)});
        for (size_t c=1;c<corners.size();c++)
        {
            if (std::find(brk.begin(), brk.end(), int(c-1))!=brk.end()) {at+=1; tk.back().second+="|"+lab(c);}
            else {at+=size_t(pointsPerSegment); tk.push_back({at, lab(c)});}
        }
        nb::list ticks;
        for (const auto& [i0, l] : tk) ticks.append(nb::make_tuple(i0, l));
        nb::dict d;
        d["k"]        = K;
        d["distance"] = D;
        d["up"]       = channel(up);
        if (polarized) d["down"] = channel(down); else d["down"] = nb::none();
        d["ticks"]    = ticks;
        d["edges"]    = nb::make_tuple(edgeDict(0), edgeDict(1));
        return d;
    }
    //! The crystal's standard band path (qcb_solid_standard_path): {corners, labels, breaks, source}; RuntimeError when it has none.
    nb::object StandardBandPath() const
    {
        nb::dict j = nb::cast<nb::dict>(json_call([&](char* out, int n){ nb::gil_scoped_release nogil; return qcb_solid_standard_path(h, out, n); }));
        if (j.contains("error")) throw std::runtime_error(nb::cast<std::string>(j["error"]));
        return j;
    }
    std::string Resolved() const
    {
        std::string out(size_t(qcb_solid_resolved(h, nullptr, 0)) + 1, '\0');
        out.resize(size_t(qcb_solid_resolved(h, out.data(), int(out.size()))));
        return out;
    }

private:
    qcb_solid* h = nullptr;
};

//! A SAVED STATE, DRAWN (qcb_view): a reopened run's fields and levels, from its spec and its state file, with no live calculation.
class StateView
{
public:
    //! A molecule's: the structure and the options that identify its basis (the SCF knobs play no part).
    static StateView* Molecule(const std::vector<int>& Z, const std::vector<double>& pos, const std::string& basis, const std::string& model,
                               bool symmetry, bool polarized, int multiplicity, const std::string& pp, const std::string& basisFile,
                               const std::string& angular, const std::string& path, const std::vector<double>& netCharges)
    {
        if (pos.size() != 3*Z.size()) throw std::invalid_argument("positions must be flat 3N (bohr)");
        CheckNetCharges(netCharges, Z.size());
        check_numbers("positions", pos);
        const qcb_request req{Z.data(), int(Z.size()), pos.data(), basis.c_str(), model.c_str(), pp.c_str(), "DIIS",
                              symmetry ? 1 : 0, polarized ? 1 : 0, multiplicity, 1, 0, 0, 0.0, 0.0, 0, 0.0, 0.0, 0, 0, 0.0, -1.0,
                              0.0, 0.0, 0.0, 0.0, "", 0.0, basisFile.c_str(), "Default", angular.c_str(),
                              netCharges.empty() ? nullptr : netCharges.data()};
        return Open([&](int* refused, char* err){ return qcb_view_molecule(&req, path.c_str(), refused, err, errlen); });
    }
    //! A radial atom's: Z, net charge and its options (deck spelling), as Calculator.atom.
    static StateView* Atom(int Z, int charge, const std::string& optionsJson, const std::string& path)
    {
        return Open([&](int* refused, char* err){ return qcb_view_atom(Z, charge, optionsJson.c_str(), path.c_str(), refused, err, errlen); });
    }
    //! A crystal's: its deck (the run's resolved deck, or the deck it ran).
    static StateView* Crystal(const std::string& deckJson, const std::string& path)
    {
        return Open([&](int* refused, char* err){ return qcb_view_solid(deckJson.c_str(), path.c_str(), refused, err, errlen); });
    }
    ~StateView() { qcb_view_free(h); }
    StateView(const StateView&)            = delete;
    StateView& operator=(const StateView&) = delete;

    nb::object Levels()  const { return json_call([&](char* out, int n){ return qcb_view_levels(h, out, n); }); }
    nb::object Summary() const { return json_call([&](char* out, int n){ return qcb_view_summary(h, out, n); }); }
    //! A molecule's field on the box padded `pad` past its atoms (field: 0 density, 1 spin density, 2 orbital `index`).
    nb::dict Padded(int field, int index, int n, double pad) const
    {
        check_number("pad", pad);
        auto arr = make_array({size_t(n), size_t(n), size_t(n)});
        double o[3], s[3];
        char err[errlen] = {0};
        int ok;
        { nb::gil_scoped_release nogil; ok = qcb_view_padded(h, field, index, n, pad, arr.data(), o, s, err, errlen); }
        if (!ok) throw std::runtime_error(err);
        nb::dict d = grid_dict("values", arr, o, s);
        if (field == 2) d["signed"] = true;
        return d;
    }
    //! The field on the caller's box (a crystal's cell or supercell; a molecule's too).
    nb::dict Field(int field, int index, const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing) const
    {
        check_box(n, origin, spacing);
        auto arr = make_array({size_t(n[0]), size_t(n[1]), size_t(n[2])});
        char err[errlen] = {0};
        int ok;
        { nb::gil_scoped_release nogil; ok = qcb_view_field(h, field, index, n.data(), origin.data(), spacing.data(), arr.data(), err, errlen); }
        if (!ok) throw std::runtime_error(err);
        nb::dict d = grid_dict("values", arr, origin.data(), spacing.data());
        if (field == 2) d["signed"] = true;
        return d;
    }
    //! A reopened crystal's level field on the caller's box (qcb_view_level_field), as SolidRun.level_field.
    nb::dict LevelField(int index, const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing, bool sign) const
    {
        return box_call(n, origin, spacing, [&](double* out, char* err){ return qcb_view_level_field(h, index, sign ? 1 : 0, n.data(), origin.data(),
                                                                                                         spacing.data(), out, err, errlen); });
    }
    //! A reopened crystal's band density on the caller's box (qcb_view_band_density), as SolidRun.band_density.
    nb::dict BandDensity(const std::string& window, const std::vector<int>& n, const std::vector<double>& origin,
                         const std::vector<double>& spacing, double lo, double hi, const std::string& spin) const
    {
        const auto [kind, ch] = band_codes(window, spin);
        check_number("lo", lo); check_number("hi", hi);
        return box_call(n, origin, spacing, [&](double* out, char* err){ return qcb_view_band_density(h, kind, lo, hi, ch, n.data(), origin.data(),
                                                                                                          spacing.data(), out, err, errlen); });
    }

private:
    explicit StateView(qcb_view* v) : h(v) {}
    template <class F> static StateView* Open(F&& open)
    {
        char err[errlen] = {0};
        int refused = 0;
        qcb_view* v;
        { nb::gil_scoped_release nogil; v = open(&refused, err); }
        if (!v) raise_refusal(refused, err);
        return new StateView(v);
    }
    qcb_view* h = nullptr;
};

// The crash note, for the preloaded trap (FPTrapArm.C, QCHEM_FPTRAP_PRELOAD): it cannot see this module's symbols, so they are handed over.
// Weak: absent in a process without that library.
extern "C" const char* qchem_crash_note_run();
extern "C" const char* qchem_crash_note_state();
extern "C" __attribute__((weak)) void qchem_fptrap_preload_notes(const char* (*run)(), const char* (*state)());

NB_MODULE(qchem_py, mod)
{
    if (qchem_fptrap_preload_notes) qchem_fptrap_preload_notes(qchem_crash_note_run, qchem_crash_note_state);
    mod.doc() = "qchem -> Python bridge: a molecular SCF (qchem::MoleculeCalculation, fields sampled onto grids) and a periodic one "
                "built from an input deck (qchem::deck::Prepare).";

    nb::exception<RestartRefused>(mod, "RestartRefused", PyExc_RuntimeError);
    nb::exception<SetupRefused>(mod, "SetupRefused", PyExc_ValueError);
    mod.attr("InvalidOperation") = nb::steal(PyErr_NewExceptionWithDoc("qchem_py.InvalidOperation",
        "A run or a build met an invalid floating-point operation (a NaN made, a number that does not fit an integer, a comparison with a NaN) "
        "and was ended; no state of it was saved.  `what`: which of the three, in words; `run`: the report run; `log`: the trap's lines with the "
        "backtrace, for scripts/fptrap-symbolize.", PyExc_RuntimeError, nullptr));
    mod.def("nan_trap_canary", []
    {
        char err[errlen] = {0};
        const auto trap = std::make_unique<qcb_trap>();
        qcb_trap_canary(trap.get(), err, errlen);
        raise_trap(*trap, err);
        throw std::runtime_error("a NaN was made and nothing happened: the NaN trap does not cover this session's runs");
    }, "Make a NaN as a run would, to check that this session's runs are covered: raises InvalidOperation (a plain RuntimeError when they are not).");

    nb::class_<Calculator>(mod, "Calculator")
        .def(nb::init<const std::vector<int>&, const std::vector<double>&, const std::string&, const std::string&,
                      bool, bool, int, int, const std::string&, const std::string&, int, int, double, double,
                      int, double, double, bool, int, double, double, double, double, double, double,
                      const std::string&, double, const std::string&, bool, const std::string&, const std::string&,
                      const std::string&, const std::vector<double>&, const std::string&, nb::object>(),
             nb::arg("numbers"), nb::arg("positions"), nb::arg("basis") = "dzvp", nb::arg("model") = "HF",
             nb::arg("symmetry") = false, nb::arg("polarized") = false, nb::arg("multiplicity") = 0, nb::arg("max_iter") = 100,
             nb::arg("pp") = "", nb::arg("accelerator") = "DIIS", nb::arg("mesh_radial") = 0, nb::arg("mesh_angular") = 0,
             nb::arg("relax_start") = 0.0, nb::arg("relax_max") = 0.0, nb::arg("diis_depth") = 0, nb::arg("diis_sv_tol") = 0.0,
             nb::arg("diis_engage_fd") = 0.0, nb::arg("mom") = false, nb::arg("mom_start") = 0,
             nb::arg("relax_min") = 0.0, nb::arg("ladder_switch_at") = -1.0,
             nb::arg("gate_fd") = -1.0, nb::arg("gate_drho") = -1.0, nb::arg("gate_de") = -1.0, nb::arg("gate_dfd") = -1.0,
             nb::arg("mixer") = "Auto", nb::arg("smearing_kT") = 0.0, nb::arg("restart_from") = "", nb::arg("build_only") = false, nb::arg("basis_file") = "",
             nb::arg("seed") = "", nb::arg("angular") = "", nb::arg("net_charges") = std::vector<double>{}, nb::arg("options") = "",
             nb::arg("on_iteration") = nb::none(),
             "MoleculeSetup::Resolve + converge.  Atomic numbers + flat 3N bohr positions.  on_iteration(iter, E, cells), "
             "if given, streams the SCF live (the GIL is released during the solve); cells = [(title, value, text, "
             "tolerance|None, 'log'|'linear')], the console's columns in display order; an exception it raises stops the SCF and "
             "is re-raised.  relax_start / relax_max: linear D-mixing's starting step and ceiling; diis_depth / diis_sv_tol / "
             "diis_engage_fd: DIIS's history, singular-value floor and engage [F,D] (also the Ladder's DIIS rung); mom / "
             "mom_start: the Maximum Overlap Method and its reference-capture iteration (0 = the lib's default throughout).  relax_min: the "
             "adaptive linear step's floor.  ladder_switch_at: the Ladder's DIIS -> GDM hand-off at |dE/E| below it (0 = stall only, "
             "< 0 = the lib's 1e-6).  gate_fd / gate_drho / gate_de / gate_dfd: the convergence gates [F,D], Δρ per electron, "
             "|ΔE/E|, |Δ[F,D]| (> 0 the gate, 0 = off, < 0 = the lib's default).  mixer: SCFParams::Mixing by name (Auto | Linear | "
             "Kerker | Pulay; the facade refuses what a molecule cannot mix).  smearing_kT: Fermi-Dirac smearing, Ha (0 = off).  "
             "restart_from: a saved state (run_scf's save_to file) to start from (MoleculeCalculation::Restart): an exact resume or a "
             "warm start (restarted_from() says which); a state the facade refuses raises RestartRefused; options the setup refuses (MoleculeSetup::Admit) raise SetupRefused.  build_only: BUILD the whole graph (basis, every mesh, the SCF "
             "iterator) and stop before iteration 1, filed as the report run '<ID> build'; run_scf then converges on that graph.  basis_file: a .bsd path used instead of the "
             "shipped file `basis` names (RunOptions::molecule.basisFile; `basis` is then its label).  seed / angular: the STRUCTURE-NEUTRAL "
             "options by the deck's names (a crystal's deck: solid.seed, basis.angular): seed Default (the Auto rule) | CoreGuess | Uniform | "
             "SAD | IonicSAD, angular cartesian | spherical ('' = Default / cartesian); the facade refuses a combination it cannot build.  "
             "net_charges: each site's net charge (Site::netCharge; OH- = [-1, 0]), [] = neutral -- a molecule's charge is its structure's.  "
             "options: more options as JSON in the DECK's spelling (schema 2, as atom()'s): read into RunOptions before the arguments above, "
             "its `scf` block over them (e.g. {\"scf\": {\"smearing\": {\"kind\": \"mv\", \"width\": 0.01}}}); the setup refuses what a molecule "
             "cannot run (solid.hubbard, a G-space mixer) with a policy row.")
        .def_static("atom", &Calculator::Atom, nb::arg("Z"), nb::arg("charge") = 0, nb::arg("options") = "", nb::arg("restart_from") = "",
                    nb::arg("build_only") = false, nb::arg("on_iteration") = nb::none(), nb::rv_policy::take_ownership,
                    "THE RADIAL ATOM (AtomSetup::Admit + AtomCalculation): the lone atom Z with net charge `charge`, its options as JSON in the "
                    "input deck's spelling (schema 2: top-level model, spin, scf, xc, accelerator, ... and the `atom` block; '' = every default). "
                    "restart_from / build_only / on_iteration as for a molecule.  The same Calculator: run_scf, levels, density, the report; "
                    "iterate_density as a molecule's (from on_iteration); orbital raises (its orbitals are radial): atomic_orbital(index, m) draws a level's m partner as phi(|r|) Y_lm (real Y_lm), level_partners(index) says which m a level draws.")
        .def("run_scf", &Calculator::RunSCF, nb::arg("on_iteration"), nb::arg("max_iter") = 100, nb::arg("save_to") = "",
             "Run the SCF (after build_only: on the built graph; else again from the seed), streaming each iteration; returns converged.  "
             "save_to: then save the run's state there (HDF5 'qchem-state 2.0', converged or not), filed inside the SCF's own report run "
             "as rundeck's save is; a later Calculator(..., restart_from=path) starts from it.")
        .def("judge_state", &Calculator::JudgeState, nb::arg("path"),
             "What a restart of this run from `path` would do, without doing it: {'exact', 'warm': [line, ...]} or "
             "{'refused': {'why', 'details'}}.")
        .def("restarted_from", &Calculator::RestartedFrom,
             "What this run's restart did: {'path', 'exact', 'warm', 'maxDisplacement' (bohr), 'electrons'}; None for a fresh run.")
        .def("total_energy", &Calculator::TotalEnergy)
        .def("converged",    &Calculator::Converged)
        .def("failure",      &Calculator::Failure, "Why the last SCF did not converge (SCFFailure: why, iterations, "
             "details); None when it converged.")
        .def("post",         &Calculator::Post, nb::arg("kind"), nb::arg("path") = "",
             "RUN CONTROL (qchem.RunControl, as rundeck's runctl): post 'stop' | 'save_and_stop' | 'checkpoint' to the RUNNING run_scf, "
             "applied at its next SCF iteration's end; safe from another thread.  A stop ends run_scf not converged, failure 'stopped by "
             "run control (resumable)'; path '' saves where run_scf's save_to does.")
        .def("iterations",   &Calculator::Iterations)
        .def("structure",    &Calculator::Structure)
        .def("levels",       &Calculator::Levels, "Every level, lowest first: [{'e','occ','spin','k','weight','label'}] (k fractional, Γ here).")
        .def("density",      &Calculator::Density,     nb::arg("n") = 64, nb::arg("pad") = 5.0)
        .def("spin_density", &Calculator::SpinDensity, nb::arg("n") = 64, nb::arg("pad") = 5.0,
             "m(r) = rho_up - rho_down; the zero field for an unpolarized run.")
        .def("atomic_orbital", &Calculator::AtomicOrbital, nb::arg("index"), nb::arg("m"), nb::arg("n") = 64, nb::arg("pad") = 5.0,
             "A RADIAL ATOM's level `index` (levels() order) as its m partner in 3-D: sqrt(4 pi) phi(|r|) Y_lm(r-hat) with the REAL "
             "harmonic (m = 0 is z-like), DISPLAY ONLY (the run's rho is the sphere's average of these).  {'values', 'origin', 'spacing', "
             "'signed'}.  RuntimeError with the reason (another kind, an m the level does not hold, a relativistic atom).")
        .def("level_partners", &Calculator::LevelPartners, nb::arg("index"),
             "A radial atom's level `index`: (l, [m partners atomic_orbital draws]) -- an open shell's blocks hold one m each; None for "
             "another kind.")
        .def("orbital",      &Calculator::Orbital,     nb::arg("index") = 0, nb::arg("n") = 64, nb::arg("pad") = 5.0,
             "MO `index` in levels() order (0 = lowest).")
        .def("iterate_density", &Calculator::IterateDensity, nb::arg("n") = 64, nb::arg("pad") = 5.0, nb::arg("spin") = false,
             "The CURRENT SCF iterate's density (spin=True: its spin density), sampled like density(): the latest diagonalisation's, "
             "built fresh per call.  Call it ONLY from run_scf's on_iteration callback (the compute thread, between iterations) or "
             "between runs; raises before the first iteration.")
        .def("gradient", &Calculator::Gradient, nb::arg("n") = 24, nb::arg("pad") = 4.0);

    mod.def("report", []()
    {
        std::string out(size_t(qcb_report(nullptr, 0)) + 1, '\0');
        out.resize(size_t(qcb_report(out.data(), int(out.size()))));
        return out;
    }, "The library's run record (JSON text): every run since the last clear_report, keyed \"<name>@<start>\".");
    mod.def("current_report", []()
    {
        std::string out(size_t(qcb_current_report(nullptr, 0)) + 1, '\0');
        out.resize(size_t(qcb_current_report(out.data(), int(out.size()))));
        return out;
    }, "The open run's record so far (JSON text, \"\" outside a run): call it from on_iteration, on the run's own thread.");
    mod.def("clear_report", &qcb_clear_report, "Drop the accumulated run record (a no-op while a run is open).");
    mod.def("point_group", [](const std::vector<int>& species, const std::vector<double>& pos, double tol)
    {
        if (pos.size() != 3*species.size()) throw std::invalid_argument("positions must be flat 3N (bohr)");
        check_numbers("positions", pos); check_number("tol", tol);
        char sym[64] = {0}, ab[64] = {0};
        const int order = qcb_point_group(species.data(), int(species.size()), pos.data(), tol, sym, 64, ab, 64);
        if (order < 0) throw std::runtime_error(sym);
        nb::dict d; d["symbol"] = std::string(sym); d["abelian"] = std::string(ab); d["order"] = order; return d;
    }, nb::arg("species"), nb::arg("positions"), nb::arg("tol") = qcb_default_symmetry_tol(),
       "The DETECTED molecular point group (Symmetry::StructureSymmetry): {'symbol' (Schoenflies), 'abelian' "
       "(the SCF's blocking subgroup), 'order' (0 for the linear groups)}.  species: one integer label per atom (Z, or Z "
       "combined with a moment sign to see a magnetic decoration).  tol in bohr: a run's own default, so this is the group a run finds.");
    mod.def("space_group", [](const std::vector<double>& lattice, const std::vector<int>& species,
                              const std::vector<double>& frac, double tol, const std::vector<int>& moments)
    {
        if (!moments.empty() && moments.size() != species.size()) throw std::invalid_argument("moments must be empty or one per atom");
        for (int m : moments) if (m < -1 || m > 1) throw std::invalid_argument("a moment is 1, -1 or 0 (its direction along the axis)");
        if (lattice.size() != 9 || frac.size() != 3*species.size())
            throw std::invalid_argument("lattice must be 9 (rows a, b, c) and frac flat 3N");
        check_numbers("lattice", lattice); check_numbers("frac", frac); check_number("tol", tol);
        int symmorphic = 0;
        char sym[64] = {0};
        char err[errlen] = {0};
        const int n = qcb_space_group(lattice.data(), species.data(), int(species.size()), frac.data(),
                                      moments.empty() ? nullptr : moments.data(), tol, sym, 64, &symmorphic, err, errlen);
        if (n < 0) throw std::runtime_error(err);
        nb::dict d; d["order"] = n; d["symmorphic"] = symmorphic == 1; d["symbol"] = std::string(sym); return d;
    }, nb::arg("lattice"), nb::arg("species"), nb::arg("frac"), nb::arg("tol") = qcb_default_symmetry_tol(), nb::arg("moments") = std::vector<int>(),
       "The DETECTED space group (Symmetry::StructureSymmetry) of a cell, tol in bohr (a run's own default): {'order' (a cell that is not primitive "
       "counts its inner translations), 'symmorphic', 'symbol' (the crystal class, Schoenflies)}.  moments: 1, -1 or 0 per atom; "
       "the answer is then the group that keeps every moment.");

    mod.def("materials", [](const std::string& req)
    {
        int n;
        { nb::gil_scoped_release nogil; n = qcb_materials(req.c_str(), nullptr, 0); }
        std::string out(size_t(n) + 1, '\0');
        out.resize(size_t(qcb_materials(nullptr, out.data(), int(out.size()))));
        return out;
    }, nb::arg("request"),
       "Crystal files and the materials layers (JSON text in, JSON text out; {\"error\": ...} on a refusal): list | import | "
       "importOptions | export | save | cell -- see qcb_api.h qcb_materials (the caller passes the user / workspace library paths).");

    mod.def("import_basis", [](const std::string& req)
    {
        int n;
        { nb::gil_scoped_release nogil; n = qcb_basis_import(req.c_str(), nullptr, 0); }
        std::string out(size_t(n) + 1, '\0');
        out.resize(size_t(qcb_basis_import(nullptr, out.data(), int(out.size()))));
        return out;
    }, nb::arg("request"),
       "A Gaussian94 basis (the Basis Set Exchange's text) translated into the BasisSetData layout: JSON {text, title, provenance} "
       "in, JSON {bsd, elements, maxL, notes, ecpOmitted} or {error} out (ecpOmitted: the elements left out because the set pairs them "
       "with an effective core potential).");

    mod.def("basis_offers", [](const std::string& req)
    {
        int n;
        { nb::gil_scoped_release nogil; n = qcb_basis_offers(req.c_str(), nullptr, 0); }
        std::string out(size_t(n) + 1, '\0');
        out.resize(size_t(qcb_basis_offers(nullptr, out.data(), int(out.size()))));
        return out;
    }, nb::arg("request"),
       "Which orbital bases a structure admits (qchem::OrbitalBasisOffers), as JSON text: request {'numbers','positions'[,'symmetryTol']} "
       "(one site = the radial atom) or {'cell': <materials entry>} -> {'offers': [{route, key, name, admitted, reason, blockGroup, note, "
       "optIn, kind, ppSet}]} or {'error'}.  Unsorted: the front end sorts.");
    mod.def("pseudopotentials", [](const std::string& req)
    {
        int n;
        { nb::gil_scoped_release nogil; n = qcb_pseudopotentials(req.c_str(), nullptr, 0); }
        std::string out(size_t(n) + 1, '\0');
        out.resize(size_t(qcb_pseudopotentials(nullptr, out.data(), int(out.size()))));
        return out;
    }, nb::arg("request"),
       "A pseudopotential set's q per element (PseudopotentialSet): JSON {set, elements, model?} in, JSON {set, functional, valence: "
       "{El: q}, fitted: {El: label}, checks? (with a model: Hamiltonian::PPFunctionalChecks, one per element: element, fitted, "
       "fittedLibxcIDs, run, runLibxcIDs, match, matchingModel)} or {error} out.");

    nb::class_<Threads>(mod, "Threads")
        .def(nb::init<int, int>(), nb::arg("openmp") = 0, nb::arg("blas") = 0,
             "A run's thread counts (0 = the process's own: QCHEM_OPENMP_THREADS / QCHEM_BLAS_THREADS).  Use as a context manager "
             "around any run, molecule or crystal: `with qchem_py.Threads(openmp=4): ...`; leaving restores both counts")
        .def("__enter__", [](Threads& t) -> Threads& { t.Open(); return t; }, nb::rv_policy::reference)
        .def("__exit__", [](Threads& t, nb::args) { t.Close(); });

    nb::class_<BasisContractions>(mod, "BasisContractions")
        .def(nb::init<const std::string&>(), nb::arg("deck_json"),
             "The shell what-if of a deck's basis: the deck's setup resolved as Prepare does, its untrimmed basis analysed once (analytic S per k, no grids, no SCF)")
        .def("query", &BasisContractions::Query, nb::arg("request") = "{}",
             "JSON {\"kept\": [bool per shell]} (absent: the deck's own trim) in; out: the library's basisTrimAnalysis record -- "
             "the verdict (healthy, lambdaMin, worstK, cond, aoDrops at the floor), a row per k, a row per shell (lambdaMinToggled, "
             "condToggled, aoDropsToggled, participation), deckKept and the autoTrimKept reference");

    nb::class_<StateView>(mod, "StateView", "A saved state, DRAWN: a reopened run's fields and levels from its spec and its state file -- "
                          "the run's basis and the saved D, C, eps, f; no Hamiltonian, no grids, no SCF.  Built by molecule() / crystal(); "
                          "a state that is not the spec's (another kind / basis / electrons, ANY moved atom, a missing file) raises RestartRefused; options the setup refuses raise SetupRefused.")
        .def_static("molecule", &StateView::Molecule, nb::arg("numbers"), nb::arg("positions"), nb::arg("basis"), nb::arg("model") = "HF",
                    nb::arg("symmetry") = false, nb::arg("polarized") = false, nb::arg("multiplicity") = 0, nb::arg("pp") = "",
                    nb::arg("basis_file") = "", nb::arg("angular") = "cartesian", nb::arg("path"),
                    nb::arg("net_charges") = std::vector<double>{}, nb::rv_policy::take_ownership)
        .def_static("atom", &StateView::Atom, nb::arg("Z"), nb::arg("charge"), nb::arg("options"), nb::arg("path"), nb::rv_policy::take_ownership)
        .def_static("crystal", &StateView::Crystal, nb::arg("deck"), nb::arg("path"), nb::rv_policy::take_ownership)
        .def("levels",  &StateView::Levels,  "As Calculator.levels: the saved state's every level, in the live run's order.")
        .def("summary", &StateView::Summary, "{'path','label','converged','iterations','energy','exact','warm','electrons'}: what is drawn.")
        .def("density",      [](const StateView& v, int n, double pad){ return v.Padded(0, 0, n, pad); }, nb::arg("n") = 64, nb::arg("pad") = 5.0)
        .def("spin_density", [](const StateView& v, int n, double pad){ return v.Padded(1, 0, n, pad); }, nb::arg("n") = 64, nb::arg("pad") = 5.0)
        .def("orbital", [](const StateView& v, int index, int n, double pad){ return v.Padded(2, index, n, pad); },
             nb::arg("index") = 0, nb::arg("n") = 64, nb::arg("pad") = 5.0, "Level `index`'s orbital (signed); RuntimeError with the reason "
             "when the state saved none or it is a complex Bloch orbital.")
        .def("field", [](const StateView& v, const std::vector<int>& n, const std::vector<double>& origin, const std::vector<double>& spacing,
                         bool spin, int orbital)
             { return v.Field(orbital >= 0 ? 2 : spin ? 1 : 0, orbital, n, origin, spacing); },
             nb::arg("n"), nb::arg("origin"), nb::arg("spacing"), nb::arg("spin") = false, nb::arg("orbital") = -1,
             "As SolidRun.field, on the caller's box: the density, its spin density (spin=True) or level `orbital`'s orbital.")
        .def("level_field", &StateView::LevelField, nb::arg("index"), nb::arg("n"), nb::arg("origin"), nb::arg("spacing"), nb::arg("signed") = false,
             "As SolidRun.level_field, from a reopened crystal's saved orbitals: |psi|^2 over the level's degenerate set, or its signed "
             "orbital at Γ / a time-reversal-invariant k.")
        .def("band_density", &StateView::BandDensity, nb::arg("window"), nb::arg("n"), nb::arg("origin"), nb::arg("spacing"),
             nb::arg("lo") = 0.0, nb::arg("hi") = 0.0, nb::arg("spin") = "total",
             "As SolidRun.band_density, from a reopened crystal's saved orbitals (a molecule's view refuses it: its levels draw one by one).");

    nb::class_<SolidRun>(mod, "SolidRun")
        .def(nb::init<const std::string&>(), nb::arg("deck_json"),
             "deck::Prepare: parse the input deck (JSON text, schema 1 -- the file rundeck runs) and build its periodic "
             "calculation, stopping before the SCF.  Raises RuntimeError with the library's text on a refusal (an unknown "
             "key, an unknown structure, a setup the library refuses).")
        .def("converge", &SolidRun::Converge, nb::arg("on_iteration") = nb::none(),
             "Converge the deck's schedule (deck::ScheduleToRun), on_iteration(iter, E, cells) live as for Calculator; "
             "returns converged.")
        .def("failure",      &SolidRun::Failure, "Why the last SCF did not converge; None when it converged.")
        .def("post",         &SolidRun::Post, nb::arg("kind"), nb::arg("path") = "",
             "As Calculator.post, for the running converge; path '' saves to the deck's state.save (none: no state is saved).")
        .def("total_energy", &SolidRun::TotalEnergy, "The converged total energy (hartree); None unless converged.")
        .def("iterations",   &SolidRun::Iterations)
        .def("judge_state",  &SolidRun::JudgeState, nb::arg("path"), "As Calculator.judge_state, for this crystal.")
        .def("levels",       &SolidRun::Levels, "As Calculator.levels: every level of every k-block, lowest first (k fractional; "
             "weight is the k-point's BZ weight, so sum(weight*occ) = N).")
        .def("field", &SolidRun::Field, nb::arg("n"), nb::arg("origin"), nb::arg("spacing"), nb::arg("spin") = false,
             nb::arg("iterate") = false,
             "The crystal's density (spin=True: m = rho_up - rho_down, zero when unpolarized) on the Cartesian box the caller states: "
             "n = (n0, n1, n2) points at origin + (i, j, k) * spacing (bohr; the cell's bounding box or a supercell's).  iterate=False: "
             "the LAST ATTEMPT's density, converged or not (raises before the first converge); iterate=True: the current iterate's -- only from the "
             "converge callback, or between converges.  {'values', 'origin', 'spacing'}.")
        .def("level_field", &SolidRun::LevelField, nb::arg("index"), nb::arg("n"), nb::arg("origin"), nb::arg("spacing"), nb::arg("signed") = false,
             "Level `index`'s field (levels() order) on the caller's box, once converged: |psi|^2 summed over its degenerate set at its k and "
             "spin (each orbital integrates to 1 over the cell), or signed=True: the real orbital, only at Γ or a time-reversal-invariant k "
             "(raises with the reason elsewhere).  {'values', 'origin', 'spacing'}.")
        .def("band_density", &SolidRun::BandDensity, nb::arg("window"), nb::arg("n"), nb::arg("origin"), nb::arg("spacing"),
             nb::arg("lo") = 0.0, nb::arg("hi") = 0.0, nb::arg("spin") = "total",
             "The band density of a window on the caller's box, once converged, each level counted full (VASP PARCHG's convention): "
             "window 'bands' (indices lo..hi from 0 at each k and spin), 'energies' (lo..hi hartree), 'vbm' or 'cbm' (the band-edge state "
             "and its degenerate set: a crystal's HOMO / LUMO); spin 'total', 'up', 'down' or 'moment' (up - down).  The band density of "
             "every occupied band of an insulator is rho.  {'values', 'origin', 'spacing'}.")
        .def("standard_band_path", &SolidRun::StandardBandPath,
             "The crystal's STANDARD band path: Hinuma et al.'s HPKOT convention (Comp. Mat. Sci. 128, 140 (2017)) on spglib's standardized "
             "cell, as {'corners' (fractional, this cell's reciprocal basis), 'labels', 'breaks' (corner indices with a jump after them), "
             "'source' ('HPKOT cF2, Fd-3m (227)')} -- bands()'s arguments.  Needs no SCF.  RuntimeError when spglib finds no symmetry.")
        .def("bands", &SolidRun::Bands, nb::arg("corners"), nb::arg("labels") = std::vector<std::string>{}, nb::arg("points_per_segment") = 20,
             nb::arg("num_bands") = 16, nb::arg("breaks") = std::vector<int>{},
             "e_n(k) along a k-path at the converged density, no SCF (SolidCalculation::MakeBands): corners in FRACTIONAL reciprocal "
             "coordinates (a corner off every fraction with a denominator up to 48 snaps to a 2^19 grid), one label per corner or none; breaks: "
             "the corner indices with a JUMP after them (no points to the next corner; its tick reads 'A|B').  "
             "{'k' (np, 3), 'distance' (np,) 1/bohr, 'up' (np, nb) hartree, 'down' (np, nb) or None when unpolarized, 'ticks' "
             "[(index, label)], 'edges' (up, down) each {'gapped', 'vbm', 'cbm', 'e_fermi'} from the converged run's levels}.  "
             "RuntimeError with the facade's reason when refused.")
        .def("restarted_from", &SolidRun::RestartedFrom,
             "What the deck's state.restartFrom did (as Calculator.restarted_from); None for a fresh run.")
        .def("resolved",     &SolidRun::Resolved, "The resolved deck (JSON text): every default filled in, what rundeck records.");
}
