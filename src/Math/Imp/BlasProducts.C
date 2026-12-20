// File: src/Math/Imp/BlasProducts.C  The explicit BLAS products (rationale at the module interface).
module;
#include <cblas.h>
module qchem.BlasProducts;
import std.compat;

namespace qchem::blasm
{

static void CheckAdjoint(const char* who, size_t cr, size_t cc, size_t ar, size_t ac, size_t br, size_t bc, size_t lo, size_t hi)
{
    if (ar!=br || lo>hi || hi>ar || cr!=ac || cc!=bc)
        throw std::invalid_argument(std::string("blasm::")+who+": shape mismatch (C "+std::to_string(cr)+"x"+std::to_string(cc)
                                    +", A "+std::to_string(ar)+"x"+std::to_string(ac)+", B "+std::to_string(br)+"x"+std::to_string(bc)
                                    +", rows ["+std::to_string(lo)+","+std::to_string(hi)+"))");
}
static void CheckSlab(const char* who, size_t cr, size_t cc, size_t ar, size_t ac, size_t br, size_t bc, size_t lo, size_t hi)
{
    if (cr!=ar || lo>hi || hi>ar || ac!=br || cc!=bc)
        throw std::invalid_argument(std::string("blasm::")+who+": shape mismatch (C "+std::to_string(cr)+"x"+std::to_string(cc)
                                    +", A "+std::to_string(ar)+"x"+std::to_string(ac)+", B "+std::to_string(br)+"x"+std::to_string(bc)
                                    +", rows ["+std::to_string(lo)+","+std::to_string(hi)+"))");
}

void AddAdjointProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi)
{
    CheckAdjoint("AddAdjointProduct", C.rows(), C.columns(), A.rows(), A.columns(), B.rows(), B.columns(), lo, hi);
    if (hi==lo || C.rows()==0 || C.columns()==0) return;
    cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, int(C.rows()), int(C.columns()), int(hi-lo),
                1.0, A.data()+lo, int(A.spacing()), B.data()+lo, int(B.spacing()), 1.0, C.data(), int(C.spacing()));
}

void AddAdjointProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi)
{
    CheckAdjoint("AddAdjointProduct", C.rows(), C.columns(), A.rows(), A.columns(), B.rows(), B.columns(), lo, hi);
    if (hi==lo || C.rows()==0 || C.columns()==0) return;
    const dcmplx one(1.0, 0.0);
    cblas_zgemm(CblasColMajor, CblasConjTrans, CblasNoTrans, int(C.rows()), int(C.columns()), int(hi-lo),
                &one, A.data()+lo, int(A.spacing()), B.data()+lo, int(B.spacing()), &one, C.data(), int(C.spacing()));
}

void AddSlabProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi)
{
    CheckSlab("AddSlabProduct", C.rows(), C.columns(), A.rows(), A.columns(), B.rows(), B.columns(), lo, hi);
    if (hi==lo || C.columns()==0) return;
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, int(hi-lo), int(C.columns()), int(A.columns()),
                1.0, A.data()+lo, int(A.spacing()), B.data(), int(B.spacing()), 1.0, C.data()+lo, int(C.spacing()));
}

void AddSlabProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi)
{
    CheckSlab("AddSlabProduct", C.rows(), C.columns(), A.rows(), A.columns(), B.rows(), B.columns(), lo, hi);
    if (hi==lo || C.columns()==0) return;
    const dcmplx one(1.0, 0.0);
    cblas_zgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, int(hi-lo), int(C.columns()), int(A.columns()),
                &one, A.data()+lo, int(A.spacing()), B.data(), int(B.spacing()), &one, C.data()+lo, int(C.spacing()));
}

void SlabProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi)
{
    if (lo>hi || hi>A.rows() || A.columns()!=B.rows())
        throw std::invalid_argument("blasm::SlabProduct: shape mismatch (A "+std::to_string(A.rows())+"x"+std::to_string(A.columns())+", B "
                                    +std::to_string(B.rows())+"x"+std::to_string(B.columns())+", rows ["+std::to_string(lo)+","+std::to_string(hi)+"))");
    C.resize(hi-lo, B.columns(), false);
    if (hi==lo || C.columns()==0) return;
    cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, int(hi-lo), int(C.columns()), int(A.columns()),
                1.0, A.data()+lo, int(A.spacing()), B.data(), int(B.spacing()), 0.0, C.data(), int(C.spacing()));
}

void SlabProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi)
{
    if (lo>hi || hi>A.rows() || A.columns()!=B.rows())
        throw std::invalid_argument("blasm::SlabProduct: shape mismatch (A "+std::to_string(A.rows())+"x"+std::to_string(A.columns())+", B "
                                    +std::to_string(B.rows())+"x"+std::to_string(B.columns())+", rows ["+std::to_string(lo)+","+std::to_string(hi)+"))");
    C.resize(hi-lo, B.columns(), false);
    if (hi==lo || C.columns()==0) return;
    const dcmplx one(1.0, 0.0), zero(0.0, 0.0);
    cblas_zgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, int(hi-lo), int(C.columns()), int(A.columns()),
                &one, A.data()+lo, int(A.spacing()), B.data(), int(B.spacing()), &zero, C.data(), int(C.spacing()));
}

} //namespace
