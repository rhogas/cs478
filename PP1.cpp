#include <iostream> // For input/output commands
#include <string> // Use of strings
#include <fstream> // For reading / writing files
#include <vector>
#include <seqan3/alphabet/nucleotide/dna5.hpp>
#include <seqan3/alphabet/views/char_to.hpp>
#include <seqan3/alphabet/views/translate.hpp>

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


map <char, map<char, int>> readMatrix(ifstream& file)
{
    map <char, map<char, int>> matrix;

    vector<char> columns;
    string line;

    while(getline(file, line))
    {
        istringstream rowInMatrix(line); // Necessary to choose the next element in the matrix easily with ">>"
        char symbol;

        // Retrieve the first symbol of every row of the matrix
        if (!(rowInMatrix >> symbol) || symbol == '#')
        {
            continue; // continue to next line because it is not useful or does not have any symbol
        }

        // Read the letters of each column (the first readable row s the one that defines each letter)
        if (columns.empty())
        {
            columns.push_back(symbol);

            while (rowInMatrix >> symbol)
            {
                columns.push_back(symbol);
            }
        }
        else
        {
            // 'symbol' is the row's amino acid

            for (char column : columns) 
            {
                int score;

                if (!(rowInMatrix >> score))
                {
                    cerr << "ERROR: row " << symbol << ", column " << column << '\n';
                    throw runtime_error("Invalid matrix score");
                }

                // Remember that 'symbol' is the first letter of the row, and 'column' is every letter of the map
                matrix[symbol][column] = score;
            }
        }
    }
    return matrix;
}

// Remember that 'gapOpen' is the cost of opening a new gap and 'gapExtend' is the cost of extending an opened gap
int alignmentScore(const string &sequenceDNA, const string &sequenceProtein, const vector<string>& translatedFrames, const map<char, map<char, int>>& scores, bool local, int gapOpen, int gapExtend, int frameGapOpen, int frameGapExtend)
{
    size_t sizeSequenceDNA = sequenceDNA.size();
    size_t sizeSequenceProtein = sequenceProtein.size();

    // A low score that represents an unreachable state for our program
    const int NEG = -1000000000;

    vector<vector<int>> scoreGrid(sizeSequenceDNA + 1, vector<int>(sizeSequenceProtein + 1, local ? 0 : NEG)); // The scoreGrid will start all 0 or 'NEG' depending on if we are using a local or global alignment
    
    // Scores ending with an actual codon–amino acid pair
    vector<vector<int>> matchGrid = scoreGrid;

    // These matrices store the best total alignment score ending with a gap in each sequence
    vector<vector<int>> gapInDNA(sizeSequenceDNA + 1, vector<int>(sizeSequenceProtein + 1, NEG));
    vector<vector<int>> gapInProtein(sizeSequenceDNA + 1, vector<int>(sizeSequenceProtein + 1, NEG));

    scoreGrid[0][0] = 0; // We have consumed 0 characters from both sequences
    matchGrid[0][0] = 0;

    int bestScore = 0;

    // We need to remember where the highest score is in scoreGrid
    size_t bestI = 0;
    size_t bestJ = 0;

    // i counts DNA bases; j counts protein amino acids.
    for (size_t i = 0; i <= sizeSequenceDNA; ++i)
    {
        for (size_t j = 0; j <= sizeSequenceProtein; ++j)
        {
            // Align one complete DNA codon with one amino acid
            if (i >= 3 && j >= 1 && scoreGrid[i-3][j - 1] != NEG)
            {
                size_t dnaStart = i-3;

                char aminoAcid = translatedFrames.at(dnaStart % 3).at(dnaStart / 3);

                int pairedScore = scoreGrid[i - 3][j - 1] + scores.at(aminoAcid).at(sequenceProtein[j-1]);

                matchGrid[i][j] = max(matchGrid[i][j], pairedScore);
            }
            
            // Gap in DNA, so we consume a protein amino acid
            if(j >= 1)
            {
                int beforeGap = max(matchGrid[i][j-1], gapInProtein[i][j-1]);

                if (beforeGap != NEG)
                {
                    gapInDNA[i][j] = beforeGap - gapOpen;
                }

                if (gapInDNA[i][j-1] != NEG)
                {
                    gapInDNA[i][j] = max(gapInDNA[i][j], gapInDNA[i][j-1] - gapExtend);
                }
            }

            // Gap in protein, so we skip DNA bases
            for (size_t k = 0; k < i; ++k)
            {
                int beforeGap = max(matchGrid[k][j], gapInDNA[k][j]);
                
                if (beforeGap == NEG)
                {
                    continue;
                }

                int length = i-k;
                int cost;

                if (length % 3 == 0)
                {
                    // We have a full codon, so the reading frame is preserved
                    cost = gapOpen + (length / 3 - 1) * gapExtend;
                }
                else
                {
                    // Skipped bases change the reading frame
                    cost = frameGapOpen + (length - 1) * frameGapExtend;
                }

                gapInProtein[i][j] = max(gapInProtein[i][j], beforeGap - cost);
            }

            // We continue diagonally, or we include a gap in the DNA or the protein
            scoreGrid[i][j] = max({matchGrid[i][j], gapInDNA[i][j], gapInProtein[i][j]});

            if (scoreGrid[i][j] > bestScore)
            {
                bestScore = scoreGrid[i][j];
                bestI = i;
                bestJ = j;
            }
        }
    }

    // Now, we start the traceback step
    int finalScore;
    size_t i;
    size_t j;

    if (local)
    {
        finalScore = bestScore;
        i = bestI;
        j = bestJ;
    }
    else
    {
        finalScore = scoreGrid[sizeSequenceDNA][sizeSequenceProtein];
        i = sizeSequenceDNA;
        j = sizeSequenceProtein;
    }

    // STATES
    // H = overall score, M = matched pair
    // D = gap in DNA, P = gap in protein
    char state = 'H';

    string alignedDNA;
    string alignedTranslation;
    string alignedProtein;

    // Traceback until the beginning
    while (i > 0 || j > 0)
    {
        if (state == 'H')
        {
            // In local alignment, there cannot be gaps at the beginning
            if(local && scoreGrid[i][j] == 0)
            {
                break;
            }

            // Find which grid produced this score
            if (scoreGrid[i][j] == matchGrid[i][j])
            {
                state = 'M';
            }
            else if (scoreGrid[i][j] == gapInDNA[i][j])
            {
                state = 'D';
            }
            else
            {   
                // Gap in protein is the last option
                state = 'P';
            }
        }
        else if (state == 'M')
        {
            // In local alignment, there cannot be gaps at the beginning
            if (local && matchGrid[i][j] == 0)
            {
                break;
            }

            size_t start = i-3;
            char aminoAcidDNA = translatedFrames.at(start % 3).at(start / 3);

            // Add each recovered piece to the beginning of our aligned DNA, translation and protein (traceback)
            alignedDNA = sequenceDNA.substr(start, 3) + alignedDNA; // 3 nucleotides = 1 codon = 1 aminoacid

            // I include spaces so it is the same width as the DNA
            alignedTranslation = string(" ") + aminoAcidDNA + " " + alignedTranslation;
            alignedProtein = string(" ") + sequenceProtein[j-1] + " " + alignedProtein; 

            i -= 3;
            --j;
            state = 'H';
        }
        else if (state == 'D')
        {
            int beforeGap = max(matchGrid[i][j-1], gapInProtein[i][j-1]);

            // Decide if this gaps open here, or extend an earlier gap
            if (beforeGap != NEG && gapInDNA[i][j] == beforeGap - gapOpen)
            {
                if (matchGrid[i][j-1] >= gapInProtein[i][j-1])
                {
                    state = 'M'; // Matched pair
                } 
                else
                {
                    state = 'P'; // Gap in protein
                }
            }
            else
            {
                state = 'D'; // Gap in DNA
            }

            alignedDNA = "---" + alignedDNA;
            alignedTranslation = " - " + alignedTranslation;
            alignedProtein = string(" ") + sequenceProtein[j-1] + " " + alignedProtein;

            --j;
        }
        else // Gap in protein
        {
            for (size_t k = 0; k < i; k++)
            {
                int beforeGap = max(matchGrid[k][j], gapInDNA[k][j]);

                if (beforeGap == NEG)
                {
                    continue;
                }

                int length = i-k;
                int cost;

                if (length % 3 == 0)
                {
                    cost = gapOpen + (length / 3 - 1) * gapExtend;
                }
                else
                {
                    cost = frameGapOpen + (length - 1) * frameGapExtend;
                }

                // Check if the gap starting at k explained the score stored at position [i][j]
                if (gapInProtein[i][j] != beforeGap - cost)
                {
                    continue;
                }

                string translationPart;
                string proteinPart;

                if (length % 3 == 0)
                {
                    // Show the translated complete codons
                    for (size_t start = k; start < i; start += 3)
                    {
                        char aminoAcidDNA = translatedFrames.at(start % 3).at(start / 3);

                        translationPart += string(" ") + aminoAcidDNA + " ";
                        proteinPart += " - ";
                    }
                }
                else
                {
                    // This skipped segment changes the reading frame
                    translationPart = string(length, '-');
                    proteinPart = string(length, '-');
                }

                alignedDNA = sequenceDNA.substr(k, length) + alignedDNA;
                alignedTranslation = translationPart + alignedTranslation;
                alignedProtein = proteinPart + alignedProtein;

                if (matchGrid[k][j] >= gapInDNA[k][j])
                {
                    state = 'M'; // Matched pair
                }
                else
                {
                    state = 'D'; // Gap in DNA
                }
                
                i = k;
                break;
            }
        }
    }

    // Print blocks of 60 columns (common standard)
    cout << "Score: " << finalScore << '\n';

    for (size_t start = 0; start < alignedDNA.size(); start += 60)
    {
        cout << "DNA               " << alignedDNA.substr(start, 60) << '\n';
        cout << "Translation (DNA) " << alignedTranslation.substr(start, 60) << '\n';
        cout << "Protein           " << alignedProtein.substr(start, 60) << '\n';
    }
    return finalScore;

}


int main ()
{
    cout << "\nPP1: Alignments DNA + Protein alignment\n\n";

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

    cout << "Input DNA: " << sequenceDNA << '\n';

    // Print the translated frames
    for (size_t i = 0; i < translatedFrames.size(); ++i)
    {
        cout << "Frame +" << i + 1 << ": " << translatedFrames[i] << '\n';
    }

    cout << "Input protein: " << sequenceProtein << '\n';


    ifstream matrixFile("BLOSUM62.txt");

    if (!matrixFile)
    {
        cerr << "ERROR: could not open BLOSUM62.txt";     
        return 1;
    }

    auto scoringMatrixBLOSUM62 = readMatrix(matrixFile);


    // Example penalties
    int gapOpen = 10;
    int gapExtend = 1;

    // These gaps are the cost of starting/extending a gap that changes the reading frame
    int frameGapOpen = 15; // Example opening cost
    int frameGapExtend = 0; // Set to 1 for the optinal affine model

    bool localAlignment = true;

    cout << "\nLocal alignment:\n";

    alignmentScore(sequenceDNA, sequenceProtein, translatedFrames, scoringMatrixBLOSUM62, localAlignment, gapOpen, gapExtend, frameGapOpen, frameGapExtend);

    localAlignment = false;

    cout << "\nGlobal alignment:\n";

    alignmentScore(sequenceDNA, sequenceProtein, translatedFrames, scoringMatrixBLOSUM62, localAlignment, gapOpen, gapExtend, frameGapOpen, frameGapExtend);

    

    return 0;
} 