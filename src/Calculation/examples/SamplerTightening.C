// Follow the sampler's error through one SCF, then tighten its tolerance at the next Hamiltonian build.
import std;
import qchem.SamplerTightening;

int main()
{
    qchem::SamplerTightening sampler;
    sampler.BeginSCF();
    sampler.Read(1, 0.5);                                         // delivered error / tau: under target
    sampler.Read(2, std::numeric_limits<double>::quiet_NaN());    // a failed measurement
    sampler.Read(3, 4.0);                                         // over target
    const auto scf = sampler.EndSCF();
    std::cout << "worst " << scf.worst << " at first iteration " << scf.firstOver << ", not measured in " << scf.failed << "\n";

    const auto tightened = sampler.AtBoundary();                  // the next Hamiltonian build
    if (tightened) std::cout << "tau is scaled by " << tightened->scaleNew << "\n";      // 1/(1.5 x 4)
    return scf.failed==1 && tightened && !sampler.AtBoundary() ? 0 : 1;                  // once per run
}
