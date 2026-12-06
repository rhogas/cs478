#include <iostream> // For input/output commands
#include <string> // Use of strings
#include <fstream> // For reading / writing files
#include <vector>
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

int main ()
{
    ifstream dnaFile("dna.fasta");
    ifstream proteinFile("protein.fasta");

    if (!dnaFile || !proteinFile)
    {
        cerr << "ERROR: could not open the dna or protein files";
        return 1;
    }

    string sequenceDNA = readFasta(dnaFile);
    string sequenceProtein = readFasta(proteinFile);

    // Convert DNA to library (SeqAn) symbols
    auto dna = seqan3::views::char_to<seqan3::dna5>(sequenceDNA);

    // Retrieve the three forward reading frames
    auto reading_frames = seqan3::views::translate(dna, seqan3::translation_frames::forward_frames);

    // Store each translation as an ordinary string
    vector<string> translatedFrames;

    for (auto frame : reading_frames)
    {
        string translation;

        // Translate back the library symbols to our normal symbols of the alphabet
        for (auto aminoacid : frame)
        {
            translation += seqan3::to_char(aminoacid);
        }

        translatedFrames.push_back(translation);
    }

    // Print the results.
    for (size_t i = 0; i < translatedFrames.size(); ++i)
    {
        cout << "Frame +" << i + 1 << ": " << translatedFrames[i] << '\n';
    }

    cout << "Input protein: " << sequenceProtein << '\n';

    return 0;
} 