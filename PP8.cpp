#include <iostream>
#include <string>
#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <utility>
#include <fstream>
#include <cmath>
#include <iomanip>

using namespace std;

string generateDNA(size_t length, const vector<double>& frequencies, mt19937& generator)
{
    string bases = "ACGT";

    discrete_distribution<int> chooseBase(frequencies.begin(), frequencies.end());

    string dna;

    for (size_t i = 0; i < length; ++i)
    {
        dna += bases[chooseBase(generator)];
    }

    return dna;
}

// Add copies of one random segment at randomly selected positions
string addRepeats(string& dna, size_t repLength, size_t copies, mt19937& generator)
{
    size_t originalLength = dna.size();

    // Select the source segment from the original DNA
    uniform_int_distribution<size_t> chooseSource(0, originalLength - repLength);

    string fragment = dna.substr(chooseSource(generator), repLength);

    // Select insertion positions in the original DNA.
    uniform_int_distribution<size_t> choosePosition(0, originalLength);

    vector<size_t> positions;

    for (size_t i = 0; i < copies; ++i)
    {
        positions.push_back(choosePosition(generator));
    }

    // Insert from right to left to keep added copies intact.
    sort(positions.rbegin(), positions.rend());

    for (size_t position : positions)
    {
        dna.insert(position, fragment);
    }

    return fragment;
}

vector<string> generateReads(const string& dna, size_t readLength, double coverage, double errorRate, mt19937& generator)
{
    // Use the final DNA length, including added repeats.
    size_t numberOfReads = static_cast<size_t>(ceil(coverage * dna.size() / readLength));

    uniform_int_distribution<size_t> chooseStart(0, dna.size() - readLength);

    bernoulli_distribution makeError(errorRate);

    uniform_int_distribution<int> chooseBase(0, 3);

    string bases = "ACGT";
    vector<string> reads;

    for (size_t i = 0; i < numberOfReads; ++i)
    {
        string read = dna.substr(chooseStart(generator), readLength);

        for (char& base : read)
        {
            if (makeError(generator))
            {
                // A substitution must change the original base.
                char replacement;

                do
                {
                    replacement = bases[chooseBase(generator)];
                }
                while (replacement == base);

                base = replacement;
            }
        }
        reads.push_back(read);
    }
    return reads;
}


vector<string> generateKmers(const vector<string>& reads, size_t kmerLength)
{
    vector<string> kmers;

    for (const string& read : reads)
    {
        // Move the window one base at a time
        for (size_t i = 0; i <= read.size() - kmerLength; ++i)
        {
            kmers.push_back(read.substr(i, kmerLength));
        }
    }
    return kmers;
}


struct GraphNode
{
    set<string> next;
    size_t incoming = 0;
};

using Graph = map<string, GraphNode>;

struct Contig
{
    string sequence;
    string start;
    string end;
};

// Build a graph whose nodes are (k-1)-mers.
Graph buildGraph(const vector<string>& kmers)
{
    Graph graph;

    size_t k = kmers.front().size();

    for (const string& kmer : kmers)
    {
        string from = kmer.substr(0, k - 1);
        string to = kmer.substr(1); // From first position to the end

        // Repeated k-mers represent one distinct edge
        if (graph[from].next.count(to) == 0)
        {
            graph[from].next.insert(to);
            ++graph[to].incoming;
        }
    }

    return graph;
}

// Follow one non-branching path.
Contig traceContig(const Graph& graph, const string& start, const string& next,  set<pair<string, string>>& used)
{
    // Create a Contig structure with the start k-mer
    Contig contig{start, start, start};

    string from = start;
    string to = next;

    while (used.count({from, to}) == 0)
    {
        used.insert({from, to});

        contig.sequence += to.back();
        contig.end = to;

        const GraphNode& node = graph.at(to);

        // Stop at a dead end, a split or a merge
        if (node.incoming != 1 || node.next.size() != 1)
        {
            break;
        }

        from = to;
        to = *node.next.begin();
    }

    return contig;
}

vector<Contig> extractContigs(const Graph& graph)
{
    vector<Contig> contigs;
    set<pair<string, string>> used;

    // Start paths at sources and junctions
    for (const auto& entry : graph)
    {
        const string& start = entry.first;
        const GraphNode& node = entry.second;

        // Node is completed
        if (node.incoming == 1 && node.next.size() == 1)
        {
            continue;
        }

        // Remember that traceContig continues until we find a bifurcation, and then we store it in the contigs vector
        for (const string& next : node.next)
        {
            if (used.count({start, next}) == 0)
            {
                contigs.push_back(traceContig(graph, start, next, used));
            }
        }
    }

    // Remaining edges belong to isolated non-branching cycles
    for (const auto& entry : graph)
    {
        for (const string& next : entry.second.next)
        {
            if (used.count({entry.first, next}) == 0)
            {
                contigs.push_back(traceContig(graph, entry.first, next, used));
            }
        }
    }

    return contigs;
}

// Connect contigs that share an endpoint k-1 mer
vector<pair<size_t, size_t>> getConnections(const vector<Contig>& contigs)
{
    map<string, vector<size_t>> starts;
    vector<pair<size_t, size_t>> connections;

    for (size_t i = 0; i < contigs.size(); ++i)
    {
        starts[contigs[i].start].push_back(i);
    }

    for (size_t i = 0; i < contigs.size(); ++i)
    {
        // Do the match with 'find'
        auto found = starts.find(contigs[i].end);

        // If we have found a contig...
        if (found != starts.end())
        {
            for (size_t j : found->second)
            {
                connections.push_back({i, j});
            }
        }
    }

    // We return a vector of k-mers that are connected
    return connections;
}


string formatIDs(const vector<size_t>& ids)
{
    if (ids.empty())
    {
        return "-";
    }

    string text;

    for (size_t i = 0; i < ids.size(); ++i)
    {
        if (i > 0)
        {
            text += ", ";
        }
        text += to_string(ids[i]);
    }

    return text;
}

void reportContigs(const vector<Contig>& contigs, const vector<pair<size_t, size_t>>& connections, size_t k)
{
    vector<vector<size_t>> incoming(contigs.size());
    vector<vector<size_t>> outgoing(contigs.size());

    // Collect incoming and outgoing contig IDs (this is from the function getConnections)
    for (const auto& connection : connections)
    {
        outgoing[connection.first].push_back(connection.second + 1);
        incoming[connection.second].push_back(connection.first + 1);
    }

    // Adjust the width to fit every incoming connection list
    size_t incomingWidth = 10;

    for (const auto& ids : incoming)
    {
        incomingWidth = max(incomingWidth, formatIDs(ids).size());
    }

    cout << "\nContigs: " << contigs.size() << "\n";
    cout << "Connection overlap: " << k - 1 << " bases\n\n";

    cout << left << setw(incomingWidth + 2) << "Incoming" << setw(8) << "Node" << setw(52) << "Contig sequence" << "Outgoing\n";

    for (size_t i = 0; i < contigs.size(); ++i)
    {
        // Wrap long sequences without removing any bases
        for (size_t start = 0; start < contigs[i].sequence.size(); start += 50)
        {
            bool firstLine = (start == 0);

            cout << setw(incomingWidth + 2) << (firstLine ? formatIDs(incoming[i]) : "") << setw(8) << (firstLine ? to_string(i + 1) : "") << setw(52) << contigs[i].sequence.substr(start, 50) << (firstLine ? formatIDs(outgoing[i]) : "") << "\n";
        }
    }
}

int main()
{
    cout << "\nPP8: De Bruijn Graph\n\n";

    size_t numberOfAssemblies = 10;

    // DNA generation parameters
    vector<size_t> dnaLengths = {1000, 5000, 10000};

    // Proabilities of A, C, G y T, respectively
    vector<double> frequencies = {0.25, 0.25, 0.25, 0.25};



    // Repeat parameters, that is, a segment length and additional copies.

    size_t repeatLength = 20;
    size_t numberOfRepeats = 5;


    // Sequencing and assembly parameters.
    size_t readLength = 100;
    size_t kmerLength = 31;
    double coverage = 5.0; 
    vector<double> errorRates = {0.0, 0.001, 0.01};


    // Fixed seed for reproducible results
    mt19937 generator(42);


    char answer = 'n';

    cout << "Report contigs and connections? (y/n): ";
    cin >> answer;

    bool showContigs = (answer == 'y' || answer == 'Y');


    char dnaAnswer = 'n';

    cout << "Print original DNA? (y/n): ";
    cin >> dnaAnswer;

    bool showDNA = (dnaAnswer == 'y' || dnaAnswer == 'Y');


    struct TestResult
    {
        size_t dnaLength;
        double errorRate;
        double meanContigs;
        double meanLW;
        double difference;
    };

    vector<TestResult> results;


    for (size_t dnaLength : dnaLengths)
    {
        for (double errorRate : errorRates)
        {

            // Reset the total for each parameter combination
            double totalContigs = 0.0;
            double totalLW = 0.0;

            cout << "\n\n\n\n\n\n\n--- Initial DNA length: " << dnaLength << " | Error rate: " << errorRate * 100 << "% ---\n\n";

            for (size_t assembly = 1; assembly <= numberOfAssemblies; ++assembly)
            {
                string dna =generateDNA(dnaLength, frequencies, generator);

                // Save the DNA before adding repeats (remember that dna is changed by reference in addRepeats)
                string originalDNA = dna;

                addRepeats(dna, repeatLength, numberOfRepeats, generator);

                vector<string> reads = generateReads(dna, readLength, coverage, errorRate, generator);

                vector<string> kmers = generateKmers(reads, kmerLength);

                Graph graph = buildGraph(kmers);
                vector<Contig> contigs = extractContigs(graph);

                // Coverage uses the final DNA length.
                double actualCoverage = static_cast<double>(reads.size()) * readLength / dna.size();

                // LW approximation: expected contigs = N * exp(-coverage) (from Google, not slides)
                double lwExpectedContigs = static_cast<double>(reads.size()) * std::exp(-actualCoverage);

                cout << "\n--- Assembly " << assembly << " ---\n\n";

                if (showDNA)
                {
                    cout << "Original DNA: " << originalDNA << "\n\n";
                }

                cout << "Final DNA length: " << dna.size() << "\n";
                cout << "Read length: " << readLength << "\n";
                cout << "Reads generated: " << reads.size() << "\n";
                cout << "Actual coverage: " << actualCoverage << "\n";
                cout << "k-mer length: " << kmerLength << "\n";
                cout << "Contigs obtained: " << contigs.size() << "\n";
                cout << "LW expected contigs: " << lwExpectedContigs << "\n";

                totalContigs += contigs.size();
                totalLW += lwExpectedContigs;

                // Print the graph (contigs and connections)
                if (showContigs)
                {
                    reportContigs(contigs, getConnections(contigs), kmerLength);
                }
            }

            double meanContigs = totalContigs / numberOfAssemblies;
            double meanLW = totalLW / numberOfAssemblies;
            double difference = abs(meanContigs - meanLW);

            results.push_back({dnaLength, errorRate, meanContigs, meanLW, difference});

            cout << "\n--- Averages ---\n";
            cout << "Mean contigs obtained: " << meanContigs << "\n";
            cout << "LW expected contigs: " << meanLW << "\n";
            cout << "Absolute difference (initial DNA length: " << dnaLength << ", error rate: " << errorRate * 100 << "%): " << difference << "\n";
        }
    }

    cout << "\n\n\n--- Final results ---\n\n";

    cout << left<< setw(14) << "Initial DNA" << setw(12) << "Error (%)" << setw(18) << "Mean contigs" << setw(18) << "LW expected" << "Abs. difference\n";

    cout << fixed << setprecision(3);

    for (const auto& result : results)
    {
        cout << left << setw(14) << result.dnaLength << setw(12) << result.errorRate * 100 << setw(18) << result.meanContigs << setw(18) << result.meanLW << result.difference << "\n";
    }
}