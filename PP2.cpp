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
int alignmentScore(const string &sequence1, const string &sequence2, const map<char, map<char, int>>& scores, vector<vector<bool>>& usedPairs, int gapOpen, int gapExtend, int alignmentNumber)
{
    size_t sizeSequence1 = sequence1.size();
    size_t sizeSequence2 = sequence2.size();

    // A low score that represents an unreachable state for our program
    const int NEG = -1000000000;

    // I will do a local alignment by default
    vector<vector<int>> scoreGrid(sizeSequence1 + 1, vector<int>(sizeSequence2 + 1, 0));

    vector<vector<int>> matchGrid = scoreGrid;


    // These matrices store the best total alignment score ending with a gap in each sequence
    vector<vector<int>> gapInSequence1(sizeSequence1 + 1, vector<int>(sizeSequence2 + 1, NEG));
    vector<vector<int>> gapInSequence2(sizeSequence1 + 1, vector<int>(sizeSequence2 + 1, NEG));

    scoreGrid[0][0] = 0; // We have consumed 0 characters from both sequences
    matchGrid[0][0] = 0;

    int bestScore = 0;

    // We need to remember where the highest score is in scoreGrid
    size_t bestI = 0;
    size_t bestJ = 0;

    // i counts DNA bases; j counts protein amino acids.
    for (size_t i = 1; i <= sizeSequence1; ++i)
    {
        for (size_t j = 1; j <= sizeSequence2; ++j)
        {            
            // Previously used position pairs remain zero in matchGrid
            if(!usedPairs[i][j])
            {
                matchGrid[i][j] = max(0, scoreGrid[i-1][j-1] + scores.at(sequence1[i-1]).at(sequence2[j-1]));
            }



            // If gap in sequence 1, then consume a character from sequence 2
            gapInSequence1[i][j] = max({matchGrid[i][j-1] - gapOpen, gapInSequence2[i][j - 1] - gapOpen, gapInSequence1[i][j - 1] - gapExtend});


            // If gap in sequence 2, then consume a character from sequence 1
            gapInSequence2[i][j] = max({matchGrid[i-1][j] - gapOpen, gapInSequence1[i-1][j] - gapOpen, gapInSequence2[i-1][j] - gapExtend});

            scoreGrid[i][j] = max({matchGrid[i][j], gapInSequence1[i][j], gapInSequence2[i][j]});

            if (scoreGrid[i][j] > bestScore)
            {
                bestScore = scoreGrid[i][j];
                bestI = i;
                bestJ = j;
            }
        }
    }

    if (bestScore == 0)
    {
        return 0;
    }

    // Now, we start the traceback step
    size_t i = bestI;
    size_t j = bestJ;

    // STATES
    // H = overall score, M = matched pair
    // A = gap in sequence1, B = gap in sequence2
    char state = 'H';

    string alignedSequence1;
    string alignedSequence2;

    // Traceback until the beginning
    while (i > 0 || j > 0)
    {
        if (state == 'H')
        {
            // In local alignment, there cannot be gaps at the beginning
            if(scoreGrid[i][j] == 0)
            {
                break;
            }

            // Find which grid produced this score
            if (scoreGrid[i][j] == matchGrid[i][j])
            {
                state = 'M';
            }
            else if (scoreGrid[i][j] == gapInSequence1[i][j])
            {
                state = 'A';
            }
            else
            {   
                // Gap in sequence 2 is the last option
                state = 'B';
            }
        }
        else if (state == 'M')
        {
            // In local alignment, there cannot be gaps at the beginning
            if (matchGrid[i][j] == 0)
            {
                break;
            }

            // This position cannot appear in later assignments
            usedPairs[i][j] = true;

            alignedSequence1 = sequence1[i-1] + alignedSequence1;
            alignedSequence2 = sequence2[j-1] + alignedSequence2;

            --i;
            --j;
            state = 'H';
        }
        else if (state == 'A')
        {
            int beforeGap = max(matchGrid[i][j-1], gapInSequence2[i][j-1]);

            // Decide if this gaps open here, or extend an earlier gap
            if (gapInSequence1[i][j] == beforeGap - gapOpen)
            {
                if (matchGrid[i][j-1] >= gapInSequence2[i][j-1])
                {
                    state = 'M'; // Matched pair
                } 
                else
                {
                    state = 'B'; // Gap in sequence2
                }
            }
            else
            {
                state = 'A'; // Gap in sequence1
            }

            alignedSequence1 = "-" + alignedSequence1;
            alignedSequence2 = sequence2[j-1] + alignedSequence2;
            --j;
        }
        else // Gap in sequence2
        {
            int beforeGap = max(matchGrid[i-1][j], gapInSequence1[i-1][j]);

            // Decide if this gaps open here, or extend an earlier gap
            if (gapInSequence2[i][j] == beforeGap - gapOpen)
            {
                if (matchGrid[i-1][j] >= gapInSequence1[i-1][j])
                {
                    state = 'M'; // Matched pair
                } 
                else
                {
                    state = 'A'; // Gap in sequence1
                }
            }
            else
            {
                state = 'B'; // Continue the gap in sequence2
            }

            alignedSequence1 = sequence1[i-1] + alignedSequence1;
            alignedSequence2 = "-" + alignedSequence2;

            --i;
        }
    }

    // Print blocks of 60 columns (common standard)
    cout << "\nAlignment: " << alignmentNumber << ". Score: " << bestScore << '\n';

    for (size_t start = 0; start < alignedSequence1.size(); start += 60)
    {
        cout << "Sequence 1 " << alignedSequence1.substr(start, 60) << "\n";
        cout << "Sequence 2 " << alignedSequence2.substr(start, 60) << "\n";
    }
    return bestScore;

}


int main ()
{
    cout << "\n\nPP2: Suboptimal alignments\n\n";

    ifstream firstSequence("sequence1.fasta");
    ifstream secondSequence("sequence2.fasta");

    if (!firstSequence || !secondSequence)
    {
        cerr << "ERROR: could not open the dna or protein files";
        return 1;
    }

    string matrixFilename;

    cout << "Enter scoring matrix filename, recalling it is case sensitive (e.g.: 'BLOSUM62.txt', without quotes): ";
    getline(cin, matrixFilename);

    ifstream matrixFile(matrixFilename);

    if (!matrixFile)
    {
        cerr << "ERROR: could not open the matrix file";     
        return 1;
    }

    string sequence1 = readFasta(firstSequence);
    string sequence2 = readFasta(secondSequence);
    auto scoringMatrix = readMatrix(matrixFile);

    // Remember position pairs across all alignment runs
    vector<vector<bool>> usedPairs(sequence1.size() + 1, vector<bool>(sequence2.size() + 1, false));


    int n;
    cout << "How many alignments 'n' would you like?\n";

    while(!(cin >> n) || n <= 0)
    {
        cout << "Please, introduce a valid integer.\n";
        cout << "How many alignments would you like?\n";
        cin >> n;
    }

    int gapOpen = 10;
    int gapExtend = 1;

    for (int i = 0; i < n; ++i)
    {
        int score = alignmentScore(sequence1, sequence2, scoringMatrix,  usedPairs, gapOpen, gapExtend, i+1);

        if (score == 0)
        {
            cout << "There are not more positive alignments";
            break;
        }
    }

    return 0;
} 