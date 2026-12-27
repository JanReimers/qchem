// Ask which occupied channels a basis trim would empty, before anything is built.
import std;
import qchem.BasisTrimPolicy;

int main()
{
    // In this file all four s contractions of Li share one set of five exponents: trimming that set takes every s function.
    qchem::BasisSet::Gaussian::LMultipletTrim trim;
    trim.removed.push_back({3, 0, {7.1300267906, 1.9834505548, 0.6105485339, 0.1046469034, 0.0381839737}});

    const auto emptied = qchem::policy::ChannelsEmptiedBy(trim, "tzv2p_molopt_pbe.bsd", {{"Li",3}, {"O",6}});
    for (const auto& c : emptied)
        std::cout << c.element << " q" << c.q << " (" << c.configuration << ") is left with no function of l=" << c.l << "\n";
    return emptied.size()==1 && emptied[0].l==0 ? 0 : 1;
}
