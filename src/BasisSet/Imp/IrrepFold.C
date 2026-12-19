// File: BasisSet/Imp/IrrepFold.C  The FoldPlan's bodies (qchem.BasisSet.IrrepFold's interface holds declarations only).
module qchem.BasisSet.IrrepFold;

namespace qchem::BasisSet
{

FoldParentRows FoldParentRows::Dense (mat_t<double> rows) {FoldParentRows r; r.itsDense=std::move(rows); r.itsIsDense=true; return r;}
FoldParentRows FoldParentRows::Images(PointImages images) {FoldParentRows r; r.itsImages=std::move(images); return r;}
const mat_t<double>& FoldParentRows::DenseRows() const
{
    if (!itsIsDense) throw std::logic_error("FoldParentRows: a dense parent table was asked of a Bloch image record");
    return itsDense;
}
const PointImages& FoldParentRows::ImageRows() const
{
    if (itsIsDense) throw std::logic_error("FoldParentRows: a Bloch image record was asked of a dense parent table");
    return itsImages;
}

namespace
{
template <class T> void AddTo(std::map<uint64_t, const IrrepFoldAdjoint<T>*>& m, const Orbital_1E_IBS<T>& block, const IrrepFoldAdjoint<T>& fold)
{
    if (!m.emplace(block.Instance().Serial(), &fold).second)
        throw std::logic_error("FoldPlan::Add: the block "+block.Name()+" is in the plan twice");
}
template <class T> const IrrepFoldAdjoint<T>* FindIn(const std::map<uint64_t, const IrrepFoldAdjoint<T>*>& m, bool planEmpty,
                                                    const Orbital_1E_IBS<T>& block)
{
    if (planEmpty) return nullptr;
    const auto it=m.find(block.Instance().Serial());
    if (it==m.end())
        throw std::logic_error("FoldPlan::Find: the block "+block.Name()+" is not in the fold plan its sampler was built with "
                               "(a block built after the plan, or by another basis)");
    return it->second;
}
} // namespace

void FoldPlan::Add(const Orbital_1E_IBS<double>& block, const IrrepFoldAdjoint<double>& fold) {AddTo(itsReal,  block, fold);}
void FoldPlan::Add(const Orbital_1E_IBS<dcmplx>& block, const IrrepFoldAdjoint<dcmplx>& fold) {AddTo(itsBloch, block, fold);}
const IrrepFoldAdjoint<double>* FoldPlan::Find(const Orbital_1E_IBS<double>& block) const {return FindIn(itsReal,  empty(), block);}
const IrrepFoldAdjoint<dcmplx>* FoldPlan::Find(const Orbital_1E_IBS<dcmplx>& block) const {return FindIn(itsBloch, empty(), block);}

} // namespace qchem::BasisSet
