/***********************************************************************
See ParameterReader.h for the public parameter interface.
09-09-2011 Zhi Qiu
Ver 1.02
***********************************************************************/

#include <iostream>
#include <fstream>
#include <cerrno>
#include <cmath>
#include "stdlib.h"

#include "Arsenal.h"
#include "ParameterReader.h"

using namespace std;
using namespace ARSENAL;

//----------------------------------------------------------------------
ParameterReader::ParameterReader()
{
  names = new vector<string>;
  values = new vector<double>;
}


//----------------------------------------------------------------------
ParameterReader::~ParameterReader()
{
  delete names; // in principle garbage collection for vector should be automatic, just to be safe
  delete values;
}


//----------------------------------------------------------------------
string ParameterReader::removeComments(string str, string commentSymbol)
/*
  Remove comments from a string "str". Comments are all characters after the string "commentSymbol".
*/
{
  return str.substr(0, str.find(commentSymbol));
}


//----------------------------------------------------------------------
void ParameterReader::phraseEquationWithoutComments(string equation)
/*
  Parse an assignment like "x=1" and store its name and finite numeric value.
*/
{
  if (trim(equation).compare("")==0) return;
  size_t symbolPos = equation.find('=');
  if (symbolPos==string::npos)
  {
    cout << "ParameterReader::phraseEquationWithoutComments error: \"=\" symbol not found in equation assignment " << equation << endl;
    exit(-1);
  }
  string LHS (equation.begin(), equation.begin()+symbolPos);
  string RHS (equation.begin()+symbolPos+1, equation.end());
  const auto first=RHS.find_first_not_of(" \t\r\n");
  const auto last=RHS.find_last_not_of(" \t\r\n");
  const string token=(first==string::npos) ? string() : RHS.substr(first,last-first+1);
  char *end=nullptr;
  errno=0;
  const double value=std::strtod(token.c_str(),&end);
  if (trim(LHS).empty() || token.empty() || end==token.c_str()
      || static_cast<size_t>(end-token.c_str())!=token.size()
      || errno==ERANGE || !std::isfinite(value)) {
    std::cerr << "[parameters]: invalid numeric value for " << trim(LHS) << std::endl;
    std::exit(EXIT_FAILURE);
  }
  setVal(LHS,value);
}


//----------------------------------------------------------------------
long ParameterReader::find(string name)
/*
  Check if the parameter with "name" already exists in the internal "names" list. If yes, it returns its
*/
{
  for (unsigned long ii=0; ii<names->size(); ii++)
    if ((*names)[ii].compare(toLower(trim(name)))==0) return ii;
  return -1;
}


//----------------------------------------------------------------------
void ParameterReader::phraseOneLine(string str, string commentSymbol)
/*
  Interpret a string like " x  = 1.1  #bla " to get the associated parameter name and value information, and put them into the internal variables "names" and "values".
*/
{
  if (trim(str).compare("")==0) return;
  phraseEquationWithoutComments(removeComments(str, commentSymbol));
}


//----------------------------------------------------------------------
void ParameterReader::readFromFile(string filename, string commentSymbol)
/*
  Read all lines in a file as parameter assignment list. Each line is processed by the phraseOneLine function.
*/
{
  ifstream parameterFile(filename.c_str());
  if (!parameterFile)
  {
    cout << "ParameterReader::readFromFile error: file " << filename << " does not exist." << endl;
    exit(-1);
  }
  char buffer[9999];
  while (!parameterFile.eof())
  {
    parameterFile.getline(buffer, 9999);
    phraseOneLine(buffer, commentSymbol);
    //echo(); // for debug
  }
  parameterFile.close();
}


//----------------------------------------------------------------------
void ParameterReader::readFromArguments(long argc, char * argv[], string commentSymbol, long start_from)
/*
  Read all strings in argv[]. Each string is processed by the phraseOneLine function.
*/
{
  for (long ii=start_from; ii<argc; ii++) phraseOneLine(argv[ii], commentSymbol);
}


//----------------------------------------------------------------------
bool ParameterReader::exist(string name)
/*
  Return true if parameter with "name" is registered.
*/
{
  return find(name)==-1 ? false: true;
}


//----------------------------------------------------------------------
void ParameterReader::setVal(string name, double value)
/*
  Set the parameter with "name" to "value". It is appended to the internal "names" and "values" vector if "name" does not exist; otherwise it is rewitten.
*/
{
  long idx = find(name);
  if (idx==-1)
  {
    names->push_back(toLower(trim(name))); values->push_back(value);
  }
  else
  {
    (*names)[idx]=toLower(trim(name)); (*values)[idx]=value;
  }
}


//----------------------------------------------------------------------
double ParameterReader::getVal(string name)
/*
  Get the value for the parameter with "name".
*/
{
  requested_.insert(toLower(trim(name)));
  long idx = find(name);
  if (idx!=-1)
    return (*values)[idx];
  else
  {
    cout << "ParameterReader::getVal error: parameter with name " << name << " not found." << endl;
    exit(-1);
  }
}


//----------------------------------------------------------------------
double ParameterReader::getVal(string name, double value) {
    requested_.insert(toLower(trim(name)));
    long idx = find(name);
    if (idx!=-1) {
        return (*values)[idx];
    } else {
        cout << "[parameters]: " << name << " not set; using the default value "
             << value << endl;
        return(value);
    }
    return(value);
}


//----------------------------------------------------------------------
namespace {
int checked_switch(const string &name, double value) {
  if (value != 0.0 && value != 1.0) {
    std::cerr << "[parameters]: " << name << " must be 0 or 1; got "
              << value << std::endl;
    std::exit(EXIT_FAILURE);
  }
  return static_cast<int>(value);
}
}  // namespace

int ParameterReader::getSwitch(string name) {
  return checked_switch(name, getVal(name));
}

int ParameterReader::getSwitch(string name, int default_value) {
  return checked_switch(name, getVal(name, default_value));
}


//----------------------------------------------------------------------
void ParameterReader::echo()
/*
  Print out all stored parameters to screen.
*/
{
  if (signed(names->size())==0) return;
  for (unsigned long ii=0; ii<names->size(); ii++) cout << (*names)[ii] << "=" << (*values)[ii] << "  ";
  cout << endl;
}


//----------------------------------------------------------------------
vector<string> ParameterReader::unusedNames(const vector<string> &accepted) const
{
  vector<string> unused;
  for (const string &name : *names) {
    if (requested_.count(name)) continue;
    bool ignored=false;
    for (const string &item : accepted) ignored = ignored || (item==name);
    if (!ignored) unused.push_back(name);
  }
  return unused;
}


//----------------------------------------------------------------------
size_t ParameterReader::warnUnused(const vector<string> &accepted) const
{
  const vector<string> unused=unusedNames(accepted);
  for (const string &name : unused) {
    std::cerr << "[parameters]: warning: parameter '" << name
              << "' is not used by this executable (check the spelling)"
              << std::endl;
  }
  return unused.size();
}
