// Read a json text, change it and write it out.
import std;
import qchem.Json;

int main()
{
    nlohmann::json deck = nlohmann::json::parse(R"({"material": "NaF", "ecut": 60})");

    const double ecut  = deck.value("ecut", 40.0);        // 60: stated in the text
    const int    iters = deck.value("maxIter", 100);      // 100: not stated, so the default given here
    deck["result"] = {{"Etot", -24.5}, {"converged", true}};

    int entries = 0;
    for (const auto& [key, value] : deck.items())
    {
        std::cout << key << " = " << value << "\n";
        entries++;
    }
    std::cout << deck.dump(2) << "\n";                    // 2 = indent
    return ecut == 60 && iters == 100 && entries == 3 && deck["result"]["Etot"] == -24.5 ? 0 : 1;
}
