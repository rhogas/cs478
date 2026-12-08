#include <iostream> // For input/output commands
#include <string> // Use of strings
#include <fstream> // For reading / writing files
#include <vector>
#include <map>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#include <utility>
#include <seqan3/alphabet/nucleotide/dna5.hpp>
#include <seqan3/alphabet/views/char_to.hpp>
#include <seqan3/alphabet/views/translate.hpp>

using namespace std;

string readFasta(ifstream& file)
{
    string sequence;
    string line;

    while (getline(file, line))
    {
        // Skip empty lines and FASTA headers
        if (line.empty() || line[0] == '>')
        {
            continue;
        }
        sequence += line;
    } 
    return sequence;
}

bool isStopCodon(const string& codon)
{
    return codon == "TAA" || codon == "TAG" || codon == "TGA";
}


string findLongestSplicedORF(const string& dna, string& splicedDNA, const string& intronStart = "AG", const string& intronEnd = "GT")
{

    struct State
    {
        string orf;
        string prefix; // Retained DNA before and within this ORF
    };

    // We need to take into account the 0, 1 or 2 bases of an unfinished codon
    // Dynamic programming is essential
    vector<map<string, State>> dp(dna.size() + 1);
    map<string, State> openIntrons;

    string bestORF;
    string bestPrefix;
    size_t bestEnd = 0;

    for (size_t i = 0; i <= dna.size(); ++i)
    {
        map<string, State>& states = dp[i];

        // A new ORF may begin at any position. We have to be sure that we get a complete 'State' object
        State& complete = states[""];

        if (complete.orf.empty())
        {
            complete.prefix = dna.substr(0, i);
        }

        // Only complete codons can finish the reported ORF
        if (complete.orf.size() > bestORF.size())
        {
            bestORF = complete.orf;
            bestPrefix = complete.prefix;
            bestEnd = i;
        }

        if (i == dna.size())
        {
            break; // We have finished checking
        }

        // Close possible introns, removing the ending 'GT' too
        if (i + 2 <= dna.size() && dna.compare(i, 2, intronEnd) == 0)
        {
            for (const auto& entry : openIntrons)
            {
                State& next = dp[i+2][entry.first];

                if (entry.second.orf.size() > next.orf.size())
                {
                    next = entry.second;
                }
            }
        }

        // Remember alternatives that start an intron at this 'AG'
        if (i + 2 <= dna.size() && dna.compare(i, 2, intronStart) == 0)
        {
            for (const auto& entry : states)
            {
                State& candidate = openIntrons[entry.first];

                if (entry.second.orf.size() > candidate.orf.size())
                {
                    candidate = entry.second;
                }
            }
        }

        // If not, retain this base
        for (const auto& entry : states)
        {
            string pending = entry.first + dna[i];

            if (pending.size() == 3)
            {
                // Includes codons formed across splice junctions
                if (isStopCodon(pending))
                {
                    continue;
                }

                pending.clear();
            }

            string orf = entry.second.orf + dna[i];
            State & next = dp[i+1][pending];

            if (orf.size() > next.orf.size())
            {
                next = {orf, entry.second.prefix + dna[i]};
            }
        }
        states.clear();
    }

    // Preserve the DNA outside the selected ORF
    splicedDNA = bestPrefix + dna.substr(bestEnd);
    return bestORF;
}


string translateORF(const string& orf)
{
    auto dna = seqan3::views::char_to<seqan3::dna5>(orf);

    // Translate dna to aminoacids as in PP1
    auto aminoAcids = seqan3::views::translate_single(dna, seqan3::translation_frames::forward_frame0);

    string protein;

    for (auto aminoAcid : aminoAcids)
    {
        protein += seqan3::to_char(aminoAcid);
    }

    return protein;
}



int main()
{   

    cout << "\n\nPP10: Generate potential transcripts\n\n";

    vector<string> genesList = {"HBA1", "HBA2", "TNF", "EPO", "FOS", "GAPDH", "LYZ", "B2M", "TTR", "SOD1"};


    for (size_t i = 0; i < genesList.size(); ++i)
    {
        string number = to_string(i + 1);
        string prefix = "P10_gens/pp10_" + number;

        ifstream dnaFile("P10_gens/pp_10_" + number + ".fasta");
        ifstream cdsFile(prefix + "_" + genesList[i] + "_cds.fasta");
        ifstream proteinFile(prefix + "_" + genesList[i] + "_protein.fasta");

        if (!dnaFile || !cdsFile || !proteinFile)
        {
            cerr << "ERROR: could not open one of the three files\n";
            return 1;
        }

        string dna = readFasta(dnaFile);
        string referenceCDS = readFasta(cdsFile);
        string referenceProtein = readFasta(proteinFile);



        string splicedDNA;
        string orf = findLongestSplicedORF(dna, splicedDNA, "AG", "GT"); // splicedDNA is edited by reference
        string protein = translateORF(orf);

        cout << "\n\n--- " << genesList[i] << " ---\n\n";

        cout << "Spliced DNA: " << splicedDNA << "\n\n";
        cout << "Predicted ORF: " << orf << "\n\n";
        cout << "Reference CDS: " << referenceCDS << "\n\n";
        cout << "Predicted protein: " << protein << "\n\n";
        cout << "Reference protein: " << referenceProtein << "\n\n";

        cout << "Predicted protein length: " << protein.size() << "\n\n";
        cout << "Reference protein length: " << referenceProtein.size() << "\n\n\n";

    }

    return 0;
}