/***********************************************************************
ParameterReader class is used to simplify the process of reading parameters from an input file and/or from the command line.
Version 1.02 (03-14-2012) Zhi Qiu
***********************************************************************/

#ifndef _ParameterReaderHeader
#define _ParameterReaderHeader

#include <set>
#include <vector>
#include <string>

class ParameterReader {
 private:
    std::vector<std::string>* names;
    std::vector<double>* values;  // store all parameter names and values
    std::set<std::string> requested_;  // lower-case names queried by getVal

    // all substring after "symbol" in "str" will be removed
    std::string removeComments(std::string str, std::string commentSymbol);

    // phrase an equation like "x=1", assume string has no comments
    void phraseEquationWithoutComments(std::string equation);

    // give the index of parameter with "name", or -1 if it does not exist
    long find(std::string name);
 public:

    ParameterReader();
    ~ParameterReader();
    // read and phrase one setting string like "x=1"
    void phraseOneLine(std::string str,
                       std::string commentSymbol=(std::string)("#"));
    // read in parameters from a file
    void readFromFile(std::string filename,
                      std::string commentSymbol=(std::string)("#"));

    // read in parameter from argument list.
    // The process starts with index="start_from".
    void readFromArguments(long argc, char * argv[],
                           std::string commentSymbol=(std::string)("#"),
                           long start_from=1);

    // check if parameter with "name" exists
    bool exist(std::string name);

    // set the parameter with "name" to value "value"
    void setVal(std::string name, double value);

    // return the value for parameter with "name"
    double getVal(std::string name);
    double getVal(std::string name, double value);

    // Return an on/off switch; any value other than 0 or 1 stops the run.
    int getSwitch(std::string name);
    int getSwitch(std::string name, int default_value);

    // print out all parameters to the screen
    void echo();

    // Names that were supplied but never requested, excluding the given
    // lower-case names (accepted for compatibility with older files).
    std::vector<std::string> unusedNames(
        const std::vector<std::string> &accepted=std::vector<std::string>()) const;

    // Print one warning per unused supplied name; returns their number.
    std::size_t warnUnused(
        const std::vector<std::string> &accepted=std::vector<std::string>()) const;
};

#endif
