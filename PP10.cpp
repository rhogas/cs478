#include <iostream> // For input/output commands
#include <string> // Use of strings
#include <fstream> // For reading / writing files
#include <vector>
#include <map>
#include <sstream>
#include <stdexcept>
#include <algorithm>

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

string findLongestORF(const string& dna)
{
    size_t bestStart = 0;
    size_t bestLength = 0;

    // Examine all three forward reading frames (+1, +2, +3)
    for (size_t frame = 0; frame < 3; ++frame)
    {
        bool insideORF = false;
        size_t start = 0;

        for (size_t i = frame; i + 3 <= dna.size(); i += 3)
        {
            string codon = dna.substr(i, 3);

            if (isStopCodon(codon))
            {
                insideORF = false;
                continue;
            }

            // Keep the earliest start until the next stop

            if (!insideORF && codon == "ATG")
            {
                start = i;
                insideORF = true;
            }

            // ATG is inclusive!

            if (insideORF)
            {
                size_t length = i+3-start;

                if (length > bestLength)
                {
                    bestStart = start;
                    bestLength = length;
                }
            }
        
        }
    }
    
    return dna.substr(bestStart, bestLength);
}

int main()
{   

    cout << "\n\nPP10: Generate potential transcripts\n\n";

    // Change the name of the file as you wish
    ifstream dnaFile("pp10.fasta");

    if (!dnaFile)
    {
        cerr << "ERROR: DNA file could not be opened\n";
        return 1;
    }

    string dna = readFasta(dnaFile);
    string orf = findLongestORF(dna);

    cout << "Longest ORF DNA: " << orf << "\n";
    cout << "Length: " << orf.size() << "\n";

    return 0;
}