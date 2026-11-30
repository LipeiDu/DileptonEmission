// GJ, 31.03.2023
// GJ, 07.11.2023
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <algorithm>
#include <array>
#include <set>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <iomanip>
#include <sstream>
#include <math.h>
#include <gsl/gsl_sf_fermi_dirac.h>
#include "data_struct.h"
#include "ThermalPhoton.h"
#include "QGP_NLO.h"

using namespace std;
using PhysConsts::hbarC;
using PhysConsts::alphaEM;

namespace {

[[noreturn]] void fail_table_read(const std::string &filename,
                                  const std::string &reason) {
  std::cerr << "[ThermalPhoton]: ERROR reading " << filename
            << ": " << reason << std::endl;
  std::exit(EXIT_FAILURE);
}

// Row-oriented tables have comment headers and exactly the declared columns.
template <std::size_t N>
bool read_table_row(std::istream &input, const std::string &filename,
                    std::size_t &line_number, std::array<double,N> &values) {
  std::string text;
  while (std::getline(input,text)) {
    ++line_number;
    text = text.substr(0,text.find('#'));
    std::istringstream row(text);
    std::string token;
    std::size_t count=0;
    while (row >> token) {
      if (count==N) fail_table_read(filename,"too many columns at line "+std::to_string(line_number));
      char *end=nullptr;
      const double value=std::strtod(token.c_str(),&end);
      if (end==token.c_str() || static_cast<std::size_t>(end-token.c_str())!=token.size())
        fail_table_read(filename,"malformed numeric row at line "+std::to_string(line_number));
      if (!std::isfinite(value))
        fail_table_read(filename,"nonfinite numeric value at line "+std::to_string(line_number));
      values[count++]=value;
    }
    if (count==0) continue;
    if (count!=N) fail_table_read(filename,"incomplete numeric row at line "+std::to_string(line_number));
    return true;
  }
  if (input.bad()) fail_table_read(filename,"I/O error while reading rows");
  return false;
}

void read_table_header(std::istream &input, const std::string &filename,
                       std::size_t lines) {
  std::string text;
  for (std::size_t i=0;i<lines;++i) {
    if (!std::getline(input,text) || text.find_first_not_of(" \t\r")==std::string::npos
        || text[text.find_first_not_of(" \t\r")]!='#')
      fail_table_read(filename,"missing comment header");
  }
}

// Endpoint tolerance is numerical roundoff, not a physical extrapolation band.
constexpr double endpoint_ulps = 64.0;

double endpoint_tolerance(double scale) {
  return endpoint_ulps*std::numeric_limits<double>::epsilon()
         *std::max(1.0, std::abs(scale));
}

[[noreturn]] void fail_rate_domain(const std::string &reason) {
  std::cerr << "[NLO rate]: domain error: " << reason << std::endl;
  std::exit(EXIT_FAILURE);
}

double bounded_coordinate(double value, double lower, double upper,
                          const char *name) {
  if (!std::isfinite(value)) fail_rate_domain(std::string(name)+" must be finite");
  const double tol = endpoint_tolerance(std::max(std::abs(lower), std::abs(upper)));
  if (std::abs(value-lower) <= tol) return lower;
  if (std::abs(value-upper) <= tol) return upper;
  if (value < lower || value > upper) {
    std::ostringstream message;
    message << std::setprecision(17) << name << "=" << value
            << " outside [" << lower << ", " << upper << "]";
    fail_rate_domain(message.str());
  }
  return value;
}

bool strictly_increasing(const std::vector<double> &values) {
  for (std::size_t i = 1; i < values.size(); ++i) {
    if (values[i] <= values[i - 1]) return false;
  }
  return true;
}

double momentum_coordinate(double value, double lower, double upper,
                           bool extrapolate) {
  if (!std::isfinite(value) || value <= 0.0)
    fail_rate_domain("k/T must be finite and positive");
  if (!extrapolate) {
    const double tol=endpoint_tolerance(std::max(std::abs(lower),std::abs(upper)));
    if (value < lower-tol || value > upper+tol) {
      std::ostringstream message;
      message << std::setprecision(17) << "k/T=" << value << " outside ["
              << lower << ", " << upper << "]; set nlo_momentum_extrapolation=1 "
              << "to extrapolate linearly in k/T";
      fail_rate_domain(message.str());
    }
    return bounded_coordinate(value,lower,upper,"k/T");
  }
  const double tol=endpoint_tolerance(std::max(std::abs(lower),std::abs(upper)));
  if (std::abs(value-lower)<=tol) return lower;
  if (std::abs(value-upper)<=tol) return upper;
  return value;
}

}  // namespace


QGP_NLO::QGP_NLO(
        std::shared_ptr<ParameterReader> paraRdr_in,
        std::string emissionProcess
        ) : ThermalPhoton{paraRdr_in, emissionProcess} {}

/*--------------------------------------------------------------------*/
// some definations

#define sgn(x) (double) ((x>0)-(x<0))
#define sz size()
#define loop(i,a,b) for(int i=a;i<b;i++)
#define OOFP 0.0795774715459476678844418816863 //1/(4*pi)

double Nc=3.;
double Cf=((Nc)*(Nc)-1)/(2.*Nc);

/*--------------------------------------------------------------------*/
// some pQCD results

double nF(double x)  { double e=exp(-x); return e/(1.+e); };
double nB(double x)  { double e=exp(-x); return e/(1.-e); };
double l1f(double x) { return +gsl_sf_fermi_dirac_0(-x); }
double l2f(double x) { return -gsl_sf_fermi_dirac_1(-x); }
double l3f(double x) { return -gsl_sf_fermi_dirac_2(-x); }

void rho_LO(double o, double k, double mu, double &rT, double &rL) { 
  // leading order result, see (2.4) of 1910.09567
  double rV, r00;
  double K2 = o*o - k*k; // note: omega, k are in units of T!
  double kp = .5*(o+k), km = .5*fabs(o-k), somk = sgn(o-k);

  rV = l1f(kp+mu)+l1f(kp-mu)-l1f(km+mu)-l1f(km-mu);
  rV = rV/k + .5*(somk+1.);
  rV *= K2*3.*OOFP;

  r00 = l3f(kp+mu)+l3f(kp-mu)-l3f(km+mu)-l3f(km-mu);
  r00 = r00*2./k + l2f(kp+mu) + l2f(kp-mu) + somk*( l2f(km+mu) + l2f(km-mu) );
  r00 = r00*6.  + .5*k*k*(somk+1.) ; 
  r00 *= -OOFP;

  rL = -K2*r00/(k*k);
  rT = .5*(rV-rL);
}

double rhoV_AMY(double alpha, double mu, double k) { // (1.9) and (1.10) of hep-ph/0111107
  double nf=3.; 
  double minf2, fcol, f2t2;
  minf2 = 4.* M_PI*alpha*(Cf/4.)*( 1. + 1.*mu*mu/(M_PI*M_PI) )  ;
  f2t2  = .041/k - .3615 + 1.01*exp(-1.35*k);
  fcol  = sqrt(1.+nf/6.)*( .548*log(12.28+1./k)*pow(k,-1.5) + .133*k/sqrt(1.+k/16.27) );

  return .5*(Nc/M_PI)*minf2*(1.-nF(k-mu)-nF(k+mu))*( -.5*log(minf2) + .5*log(2.*k) + f2t2 + fcol );
}

void rho_OPE(double o, double k, double alpha, double mu, double &rT, double &rL) {
  // operator product expansion, see appendix D of 1910.07552
  double K2 = o*o - k*k; // note: omega, k are in units of T!
  double coeff = 1. + 96.*mu*mu*OOFP*OOFP + 768.*pow(mu*OOFP,4) ;
            // = T^4 + (6/pi^2).T^2.mu^2 + (3/pi^4).mu^4 )
  rT =  OOFP*K2;
  rL =  OOFP*K2;
  rT += alpha*( 4.*OOFP*OOFP*K2 + coeff/(OOFP*OOFP*27.*K2) );
  rL += alpha*( 4.*OOFP*OOFP*K2 + coeff*(o*o+k*k)/(OOFP*OOFP*27.*K2*K2) );
}


/*--------------------------------------------------------------------*/
// for running coupling

void ThermalPhoton::RG_lookup(string fname, std::vector<double> &coupling_list, std::vector<double> &argument_list) {

  cout << "\n reading in file: [" << fname << "]" << endl;

  ifstream fin;
  fin.open(fname);
  if (!fin.is_open()) {
    fail_table_read(fname, "unable to open file");
  }

  read_table_header(fin,fname,2);
  coupling_list.clear(); argument_list.clear();
  std::size_t line_number=2;
  std::array<double,3> row;
  while (read_table_row(fin,fname,line_number,row)) {
    if (row[0]<=0.0 || row[2]<0.0)
      fail_table_read(fname,"coupling scales must be positive and values nonnegative");
    argument_list.push_back(row[0]);
    coupling_list.push_back(row[2]);
  }

  if (argument_list.size() < 2
      || coupling_list.size() != argument_list.size()) {
    fail_table_read(fname, "expected at least two coupling rows");
  }
  if (!strictly_increasing(argument_list)) {
    fail_table_read(fname, "coupling scale must be strictly increasing");
  }

  cout << " ... done!" << endl;
  cout << endl;
}


/*--------------------------------------------------------------------*/
// grid structure (for look-up table)

int id(double _x, double *x, int nx) { // locate _x (assume x[nx] ordered)

  int iU=nx-1, iM, iL=0;
  while (iU-iL > 1) {
    iM = (iU+iL) >> 1; // midpoint
    if (_x >= x[iM]) iL=iM;
    else iU=iM;
  }

  return iL;
}


ThermalPhoton::Line::Line(std::vector<double>  &_x, std::vector<double> &_F)
    : nx(_x.sz), x(&_x[0]) 
{
  // prototype for interp. of F(x) ... 1-dimensional arg.
  F = new double[nx];
  auto val = &_F[0];
  loop(i,0,nx) {
    F[i] = (val++)[0];
  }
  x_min = *min_element(_x.begin(),_x.end()); x_max = *max_element(_x.begin(),_x.end());
}


double ThermalPhoton::Line::interp(double _x) 
{
  _x = bounded_coordinate(_x, x_min, x_max, "Q/Lambda");
  int i=id(_x,x,nx);
  double res, a;
  a = (_x-x[i])/(x[i+1]-x[i]);
  // a,b,c,d (each value between 0 and 1)
  res = (1.-a)*F[i] + (a)*F[i+1]
      ; // linear interp
  return res;
}


ThermalPhoton::Table::Table(std::vector<double>  &_x, std::vector<double>  &_y, std::vector<double>  &_z, std::vector<double>  &_w, std::vector<double>  &_F) 
    : nx(_x.size()), ny(_y.size()), nz(_z.size()), nw(_w.size()), x(&_x[0]), y(&_y[0]), z(&_z[0]), w(&_w[0])
{
  // prototype for interp. of F(x,y,z,w)
  // arrays: x[nx], y[ny], z[nz], w[nw], matrix F[nx][ny][nz][nw]
  // Implementation of Table constructor...

  F = new double***[nx];
  auto val = &_F[0];
  for(int i=0;i<nx;i++) {
    F[i] = new double**[ny];
    for(int j=0;j<ny;j++) {
    F[i][j] = new double*[nz];
      for(int k=0;k<nz;k++) {
        F[i][j][k] = new double[nw];
        for(int l=0;l<nw;l++) {
          F[i][j][k][l] = (val++)[0]; // populate grid
        }
      }
    }
  }

  x_min = *min_element(_x.begin(),_x.end());
  x_max = *max_element(_x.begin(),_x.end());
  y_min = *min_element(_y.begin(),_y.end());
  y_max = *max_element(_y.begin(),_y.end());
  z_min = *min_element(_z.begin(),_z.end());
  z_max = *max_element(_z.begin(),_z.end());
  w_min = *min_element(_w.begin(),_w.end());
  w_max = *max_element(_w.begin(),_w.end());
}


double ThermalPhoton::Table::interp(double _x, double _y, double _z, double _w) {
  _x = bounded_coordinate(_x, x_min, x_max, "alpha_s");
  _y = bounded_coordinate(_y, y_min, y_max, "muB/T");
  _z = bounded_coordinate(_z, z_min, z_max, "M/T");
  _w = momentum_coordinate(_w, w_min, w_max, extrapolate_momentum);

  int i=id(_x,x,nx), j=id(_y,y,ny), k=id(_z,z,nz), l=id(_w,w,nw);
  double res, a, b, c, d;
  a = (_x-x[i])/(x[i+1]-x[i]);
  b = (_y-y[j])/(y[j+1]-y[j]);
  c = (_z-z[k])/(z[k+1]-z[k]);
  d = (_w-w[l])/(w[l+1]-w[l]);

  // In-range weights lie in [0,1]; d can extend beyond it for momentum extrapolation.
  res = (1.-a)*(1.-b)*(1.-c)*(1.-d)*F[i][j][k][l] 
      + (a)*(1.-b)*(1.-c)*(1.-d)*F[i+1][j][k][l] 
      + (1.-a)*(b)*(1.-c)*(1.-d)*F[i][j+1][k][l] 
      + (1.-a)*(1.-b)*(c)*(1.-d)*F[i][j][k+1][l] 
      + (1.-a)*(1.-b)*(1.-c)*(d)*F[i][j][k][l+1] 
      + (a)*(b)*(1.-c)*(1.-d)*F[i+1][j+1][k][l] 
      + (a)*(1.-b)*(c)*(1.-d)*F[i+1][j][k+1][l] 
      + (a)*(1.-b)*(1.-c)*(d)*F[i+1][j][k][l+1] 
      + (1.-a)*(b)*(c)*(1.-d)*F[i][j+1][k+1][l] 
      + (1.-a)*(b)*(1.-c)*(d)*F[i][j+1][k][l+1] 
      + (1.-a)*(1.-b)*(c)*(d)*F[i][j][k+1][l+1] 
      + (1.-a)*(b)*(c)*(d)*F[i][j+1][k+1][l+1] 
      + (a)*(1.-b)*(c)*(d)*F[i+1][j][k+1][l+1] 
      + (a)*(b)*(1.-c)*(d)*F[i+1][j+1][k][l+1] 
      + (a)*(b)*(c)*(1.-d)*F[i+1][j+1][k+1][l] 
      + (a)*(b)*(c)*(d)*F[i+1][j+1][k+1][l+1] 
      ; // hypercube
  return res;
}

void ThermalPhoton::initialize(string fname, std::vector<double> &a_list, std::vector<double> &B_list, std::vector<double> &M_list, 
        std::vector<double> &k_list, std::vector<double> &rhoT_list, std::vector<double> &rhoL_list) {

  cout << "\n reading in file: [" << fname << "]" << endl;

  ifstream fin;
  fin.open(fname);
  if (!fin.is_open()) {
    fail_table_read(fname, "unable to open file");
  }

  read_table_header(fin,fname,1);
  a_list.clear(); B_list.clear(); M_list.clear(); k_list.clear();
  rhoT_list.clear(); rhoL_list.clear();
  std::vector<std::array<double,4>> coordinates;
  std::array<std::set<double>,4> axes;
  std::array<double,6> row;
  std::size_t line_number=1;
  while (read_table_row(fin,fname,line_number,row)) {
    coordinates.push_back({{row[0],row[1],row[2],row[3]}});
    for (std::size_t i=0;i<4;++i) axes[i].insert(row[i]);
    rhoT_list.push_back(row[4]); rhoL_list.push_back(row[5]);
  }
  a_list.assign(axes[0].begin(),axes[0].end());
  B_list.assign(axes[1].begin(),axes[1].end());
  M_list.assign(axes[2].begin(),axes[2].end());
  k_list.assign(axes[3].begin(),axes[3].end());
  std::size_t expected_size=1;
  for (const auto &axis:axes) {
    if (axis.size()<2 || expected_size>coordinates.size()/axis.size())
      fail_table_read(fname,"incomplete or inconsistent four-dimensional grid");
    expected_size*=axis.size();
  }
  if (expected_size!=coordinates.size())
    fail_table_read(fname,"incomplete or inconsistent four-dimensional grid");
  if (a_list.front()<=0.0 || M_list.front()<=0.0 || k_list.front()<=0.0)
    fail_table_read(fname,"alpha_s, mass and momentum axes must be positive");
  std::size_t index=0;
  for (double a:a_list) for (double b:B_list) for (double m:M_list) for (double k:k_list) {
    if (coordinates[index]!=std::array<double,4>{{a,b,m,k}})
      fail_table_read(fname,"grid row order/coordinates inconsistent at data row "+std::to_string(index+1));
    ++index;
  }

  cout << " ... done!" << endl;
  cout << endl;
  cout << "-> size of lattice ..."  << endl;
  cout << " number of alpha_i points: " << a_list.sz  << endl;
  cout << " number of muB points:     " << B_list.sz  << endl;
  cout << " number of M points:       " << M_list.sz  << endl;
  cout << " number of k points:       " << k_list.sz  << endl;
  cout << " nx.ny.nz.nw = " << rhoT_list.sz << endl;
  cout << endl;
}

/*--------------------------------------------------------------------*/
// interpolation & extrapolation

int approx_rho(void *input, // omega, k, alpha, muB
               struct ThermalPhoton::Table rhoT_list,
               struct ThermalPhoton::Table rhoL_list,
               double &rT, double &rL // out: T & L spectral functions
               ) {
  // -1: spacelike zero; 0: table interpolation; 1: defined continuation.
  // Momentum extrapolation is an explicit table policy; other bounds stay strict.
  double o      = ((double*)input)[0];
  double k      = ((double*)input)[1];
  double alpha  = ((double*)input)[2];
  double muB    = ((double*)input)[3];
  if (!std::isfinite(o) || !std::isfinite(k) || !std::isfinite(alpha)
      || !std::isfinite(muB)) fail_rate_domain("spectral inputs must be finite");
  if (o < 0.0 || k <= 0.0 || alpha < 0.0)
    fail_rate_domain("require omega/T >= 0, k/T > 0 and alpha_s >= 0");
  if (o < k) { rT = 0.; rL = 0.; return -1; }

  const double M2 = (o-k)*(o+k);
  if (!std::isfinite(M2) || !std::isfinite(o*o) || !std::isfinite(k*k))
    fail_rate_domain("spectral kinematics overflow");
  const double al_min = rhoT_list.x_min;
  const double M_min = rhoT_list.z_min, M_max = rhoT_list.z_max;
  const double alpha_tol = endpoint_tolerance(std::max(std::abs(al_min), std::abs(rhoT_list.x_max)));
  if (alpha >= al_min-alpha_tol)
    alpha = bounded_coordinate(alpha, al_min, rhoT_list.x_max, "alpha_s");
  muB = bounded_coordinate(muB, rhoT_list.y_min, rhoT_list.y_max, "muB/T");
  k = momentum_coordinate(k, rhoT_list.w_min, rhoT_list.w_max,
                          rhoT_list.extrapolate_momentum);
  const double mu = muB/3.; // quark chemical potential only in analytic formulas

  // The invariant mass is reconstructed from energy and momentum. Its roundoff
  // budget therefore scales with their squares, rather than only the mass.
  double M = std::sqrt(std::max(0.0, M2));
  const double mass2_tol = endpoint_tolerance(std::max({o*o, k*k, M_max*M_max}));
  if (std::abs(M2-M_min*M_min) <= mass2_tol) M = M_min;
  else if (std::abs(M2-M_max*M_max) <= mass2_tol) M = M_max;

  if (alpha<al_min) { // use LO result to extrapolate if alpha < alpha_min
    //cout << "using LO...\n";
    double LO_rT, LO_rL;
    rho_LO(o,k,mu,LO_rT,LO_rL);
    double min_rT, min_rL;
    double _in[4] = {o,k,al_min,muB}; // use boundary of grid
    approx_rho(_in,rhoT_list,rhoL_list,min_rT,min_rL);

    double weight = alpha/al_min;
    rT = weight*min_rT+(1.-weight)*LO_rT;
    rL = weight*min_rL+(1.-weight)*LO_rL; return 1;
  }
  if (M>M_max) { // use OPE expansion to extrapolate if M > M_max
    //cout << "using OPE...\n";
    double OPE_rT, OPE_rL;
    rho_OPE(o,k,alpha,mu,OPE_rT,OPE_rL);
    rT = OPE_rT;
    rL = OPE_rL; return 1;
  }
  else if (M<M_min) { // use AMY approx. formula if M < M_min
    //cout << "using AMY...\n";
    double _in[4] = {std::hypot(M_min,k),k,alpha,muB}; // use boundary of grid
    double min_rT, min_rL;
    approx_rho(_in,rhoT_list,rhoL_list,min_rT,min_rL);

    double weight = M/M_min;
    rT = weight*min_rT+(1.-weight)*rhoV_AMY(alpha,mu,k)/2.;
    rL = weight*min_rL; return 1;
  }

  rT = rhoT_list.interp(alpha,muB,M,k);
  rL = rhoL_list.interp(alpha,muB,M,k); return 0;
}

/*--------------------------------------------------------------------*/
// dimensionful emission rates

double B_(double x) { // kinematic factor
  if (4.*x>1.) 
    return 0.;
  else 
    return (1.+2.*x)*sqrt(1.-4.*x);
}

void ThermalPhoton::NLO_rate(struct ThermalPhoton::Table grid_T, struct ThermalPhoton::Table grid_L,
            double o, double k, double alpha_s, int use_running_coupling, double muB, double T, double m_l, double &rateTot, 
            double &rateT, double &rateL) {
  // NB: quantities are defined in the local rest frame, i.e. u_\mu=(1,0,0,0)
  rateTot = 0.0; rateT = 0.0; rateL = 0.0;
  if (!std::isfinite(o) || !std::isfinite(k) || !std::isfinite(muB)
      || !std::isfinite(alpha_s) || !std::isfinite(T) || !std::isfinite(m_l)
      || o < 0.0 || k < 0.0 || T <= 0.0 || m_l < 0.0)
    fail_rate_domain("require finite omega, k, muB, T, lepton mass; omega, k, mass >= 0 and T > 0");
  if (use_running_coupling != 0 && use_running_coupling != 1)
    fail_rate_domain("use_running_coupling must be 0 or 1");
  const double M2 = (o-k)*(o+k);
  // A dimensionful dilepton rate vanishes outside timelike pair phase space.
  if (!std::isfinite(M2) || !std::isfinite(o*o) || !std::isfinite(k*k))
    fail_rate_domain("dimensionful kinematics overflow");
  const double threshold2 = 4.0*m_l*m_l;
  const double threshold_tol = endpoint_ulps*std::numeric_limits<double>::epsilon()
                               *std::max({o*o, k*k, threshold2});
  if (M2 <= threshold2 || M2-threshold2 <= threshold_tol) return;

  // running coupling
  if (use_running_coupling==1)
  {
    double Q_opt, Lambda = .343; // Lambda_QCD in GeV
                               //
    Q_opt = sqrt( M2 + 4.*M_PI*M_PI*T*T + muB*muB/9. ); // choice of scale

    alpha_s = coupling.interp(Q_opt/Lambda); // use linear interp.
  }

  double prefactor = B_(m_l*m_l/M2)*(2./3.)*pow(hbarC,-4.)*pow(alphaEM,2.); 
  // units: GeV^-4.fm^-4

  // m_l, T, muB, o and k must all be given in units of GeV!
  double in[4] = {o/T, k/T, alpha_s, muB/T}; // spf is a function of o/T etc.
  double rhoT_app, rhoL_app;
  approx_rho(in,grid_T,grid_L,rhoT_app,rhoL_app);

  double prefac = prefactor*nB(o/T)*pow(T,2.)/(3.*pow(M_PI,3.)*M2);

  rateT = prefac * rhoT_app;
  rateL = prefac * rhoL_app;

  rateTot = 2.*rateT + rateL;

}

