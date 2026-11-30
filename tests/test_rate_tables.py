"""Self-contained local-rate tests with generated multilinear spectral tables."""
from __future__ import annotations
import argparse
import itertools
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

AXES = ((.05,.3,.55),(0.,3.,6.),(.25,2.,30.),(.05,3.,65.))
EPS = sys.float_info.epsilon


def table_value(a,b,m,k):
    # Multiaffine polynomials: exact multilinear interpolation includes cross terms.
    return (3+2*a+.4*b+.1*m+.02*k+.07*a*b+.003*b*m+.0002*m*k+.0001*a*b*m*k,
            1+.3*a+.2*b+.03*m+.01*k+.02*a*m+.0003*b*k+.00002*a*b*m*k)


def simpson(f, n=4096):
    # Exponential Fermi tails beyond 80 are negligible at these test points.
    h=80/n
    return h/3*(f(0)+f(80)+sum((4 if i%2 else 2)*f(i*h) for i in range(1,n)))


def lo(m,k,b):
    o=math.hypot(m,k);mu=b/3;plus=(o+k)/2;minus=(o-k)/2
    l1=lambda x:math.log1p(math.exp(-x))
    def ln(x,n):return -simpson(lambda z:z**n/(math.exp(z+x)+1))/math.factorial(n)
    rv=3*m*m/(4*math.pi)*(1+(l1(plus+mu)+l1(plus-mu)-l1(minus+mu)-l1(minus-mu))/k)
    r00=2/k*(ln(plus+mu,2)+ln(plus-mu,2)-ln(minus+mu,2)-ln(minus-mu,2))
    r00+=ln(plus+mu,1)+ln(plus-mu,1)+ln(minus+mu,1)+ln(minus-mu,1)
    rl=m*m*(6*r00+k*k)/(4*math.pi*k*k)
    return ((rv-rl)/2,rl)


def amy(a,b,k):
    mu=b/3;nf=3
    minf=4*math.pi*a/3*(1+mu*mu/math.pi**2)
    f2=.041/k-.3615+1.01*math.exp(-1.35*k)
    fcol=math.sqrt(1+nf/6)*(.548*math.log(12.28+1/k)*k**-1.5+.133*k/math.sqrt(1+k/16.27))
    return .5*3/math.pi*minf*(1-1/(math.exp(k-mu)+1)-1/(math.exp(k+mu)+1))*(-.5*math.log(minf)+.5*math.log(2*k)+f2+fcol)


def ope(a,b,m,k):
    mu=b/3;o=math.hypot(m,k);c=1/(4*math.pi)
    coeff=1+96*mu*mu*c*c+768*(mu*c)**4
    return (c*m*m+a*(4*c*c*m*m+coeff/(c*c*27*m*m)),
            c*m*m+a*(4*c*c*m*m+coeff*(o*o+k*k)/(c*c*27*m**4)))


def reference(a,b,m,k):
    if a<.05:
        edge=reference(.05,b,m,k);born=lo(m,k,b);w=a/.05
        return tuple(w*x+(1-w)*y for x,y in zip(edge,born))
    if m>30:return ope(a,b,m,k)
    if m<.25:
        edge=table_value(a,b,.25,k);w=m/.25
        return (w*edge[0]+(1-w)*amy(a,b,k)/2,w*edge[1])
    return table_value(a,b,m,k)


class RateTests(unittest.TestCase):
    probe: Path
    samples=[]

    @classmethod
    def setUpClass(cls):
        cls.directory=tempfile.TemporaryDirectory(prefix='dilepton-rate-table-')
        cls.root=Path(cls.directory.name)
        (cls.root/'ph_rates').mkdir()
        cls.table=cls.root/'ph_rates/rate_QGP_NLO_total_eqrate.dat'
        cls.coupling=cls.root/'ph_rates/table_Coupling_clipped.dat'
        with cls.table.open('w') as f:
            f.write('# alpha_s muB/T M/T k/T rhoT/T^2 rhoL/T^2\n')
            for point in itertools.product(*AXES):
                f.write(' '.join(format(x,'.17g') for x in (*point,*table_value(*point)))+'\n')
        cls.coupling.write_text('# Q/Lambda unused alpha_s\n# generated affine fixture\n'+
            ''.join(f'{x:.17g} 0 {.5-.003*x:.17g}\n' for x in [1.9,2.,5.,100.]))

    @classmethod
    def tearDownClass(cls):cls.directory.cleanup()

    def query(self, points, *, mode='rho', error=None, momentum_policy=None):
        text=''.join(f'{mode} p{i} '+ ' '.join(format(x,'.17g') for x in v)+'\n' for i,v in enumerate(points))
        command=[str(self.probe),str(Path(__file__).parent/'fixtures/parameters.dat'),
                 str(self.table),str(self.coupling)]
        if momentum_policy is not None:command.append(f'nlo_momentum_extrapolation={momentum_policy}')
        proc=subprocess.run(command,cwd=self.root,input=text,text=True,capture_output=True,timeout=30)
        if error:
            self.assertNotEqual(proc.returncode,0,proc.stdout+proc.stderr)
            self.assertIn('domain error',proc.stderr)
            self.assertIn(error,proc.stderr)
            return []
        self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
        rows=[list(map(float,line.split()[2:])) for line in proc.stdout.splitlines() if line.startswith('POINT ')]
        self.assertEqual(len(rows),len(points));self.assertTrue(all(math.isfinite(x) for row in rows for x in row))
        return rows

    def compare(self, points, branches):
        rows=self.query(points)
        for point,row,branch in zip(points,rows,branches):
            self.assertEqual(row[0],branch,point)
            expected=reference(*point)
            for value,ref in zip(row[1:3],expected):
                self.assertTrue(math.isclose(value,ref,rel_tol=2e-8,abs_tol=2e-10),(point,value,ref))
            self.samples.append(dict(alpha=point[0],muB_T=point[1],M_T=point[2],k_T=point[3],
                                     branch=branch,rhoT=row[1],rhoL=row[2],referenceT=expected[0],referenceL=expected[1]))

    def test_multilinear_nodes_and_interiors(self):
        points=list(itertools.product(*AXES));rng=random.Random(1729)
        points += [tuple(rng.uniform(axis[0],axis[-1]) for axis in AXES) for _ in range(24)]
        self.compare(points,[0]*len(points))
        direct=self.query(points,mode='direct')
        for point,row in zip(points,direct):
            for x,y in zip(row[1:3],table_value(*point)):self.assertTrue(math.isclose(x,y,rel_tol=2e-12))

    def test_explicit_linear_momentum_extrapolation(self):
        # A multiaffine oracle is exactly linear beyond either momentum edge.
        points=[(.3,3.,2.,k) for k in [.02,.05,3.,65.,80.]]
        rows=self.query(points,momentum_policy=1)
        direct=self.query(points,mode='direct',momentum_policy=1)
        for point,row,raw in zip(points,rows,direct):
            for actual,expected in zip(row[1:3],table_value(*point)):
                self.assertTrue(math.isclose(actual,expected,rel_tol=2e-12))
            for actual,expected in zip(raw[1:3],table_value(*point)):
                self.assertTrue(math.isclose(actual,expected,rel_tol=2e-12))
        # The policy also propagates through recursive continuation branches.
        points=[(.3,6.,.1,.02),(.02,6.,2.,80.),(.02,6.,.1,.02),(.3,3.,35.,80.)]
        rows=self.query(points,momentum_policy=1)
        for point,row in zip(points,rows):
            for actual,expected in zip(row[1:3],reference(*point)):
                self.assertTrue(math.isclose(actual,expected,rel_tol=2e-8,abs_tol=2e-10))
        for point in [(.3,3.,2.,.02),(.3,3.,2.,80.)]:
            self.query([point],error='k/T')
            self.query([point],momentum_policy=0,error='k/T')

    def test_momentum_policy_keeps_other_domain_checks(self):
        for point,label in [((.6,3.,2.,80.),'alpha_s'),((.3,7.,2.,80.),'muB/T'),
                            ((.3,3.,2.,0.),'k/T'),((.3,3.,2.,-.1),'k/T'),
                            ((.3,3.,2.,math.nan),'finite'),((.3,3.,2.,math.inf),'finite')]:
            self.query([point],momentum_policy=1,error=label)
        self.query([(.3,3.,.1,80.)],mode='direct',momentum_policy=1,error='M/T')
        self.query([(.3,3.,2.,3.,.3,.0005,2)],mode='rate',momentum_policy=1,error='use_running_coupling')

    def test_finite_baryon_low_mass(self):
        points=[(.3,b,m,3.) for b in [0.,3.,6.] for m in [0.,.05,.15,.25-1e-7,.25,.35]]
        self.compare(points,[1 if p[2]<.25 else 0 for p in points])

    def test_finite_baryon_low_coupling(self):
        points=[(a,b,4.,3.) for b in [0.,3.,6.] for a in [0.,.025,.05-1e-7,.05,.075]]
        self.compare(points,[1 if p[0]<.05 else 0 for p in points])

    def test_combined_continuations(self):
        points=[(.025,b,m,3.) for b in [3.,6.] for m in [.15,35.]]
        points += [(0.,b,0.,3.) for b in [0.,6.]]
        self.compare(points,[1]*len(points))

    def test_high_mass_ope(self):
        points=[(.3,b,m,3.) for b in [0.,3.,6.] for m in [30+1e-7,35.]]
        self.compare(points,[1]*len(points))

    def test_mass_endpoint_roundoff_and_two_sides(self):
        for edge in [.25,30.]:
            for k in [.05,3.,65.]:
                o=math.hypot(edge,k)
                for energy in [math.nextafter(o,-math.inf),o,math.nextafter(o,math.inf)]:
                    row=self.query([(energy,k,.3,6.)],mode='raw')[0]
                    self.assertEqual(row[0],0)
                    for value,expected in zip(row[1:3],table_value(.3,6.,edge,k)):
                        self.assertTrue(math.isclose(value,expected,rel_tol=2e-12))
        for edge,direction in [(.25,-1.),(30.,1.)]:
            for k in [.05,3.,65.]:
                budget=64*EPS*max(1.,edge*edge+k*k,k*k,30.**2)
                for factor,branch in [(.5,0),(2.,1)]:
                    energy=math.sqrt(k*k+edge*edge+direction*factor*budget)
                    self.assertEqual(self.query([(energy,k,.3,6.)],mode='raw')[0][0],branch)
        points=[(.3,3.,m,3.) for m in [.25-1e-7,.25+1e-7,30-1e-7,30+1e-7]]
        self.compare(points,[1,0,0,1])
        # Blended lower mass and alpha branches approach their same table edge.
        for point,edge in [((.3,6.,.25-1e-7,3.),(.3,6.,.25,3.)),
                           ((.05-1e-7,6.,4.,3.),(.05,6.,4.,3.))]:
            row=self.query([point])[0]
            for value,expected in zip(row[1:3],reference(*edge)):
                self.assertLess(abs(value/expected-1),3e-6)

    def test_axis_endpoint_roundoff_and_rejection(self):
        base=[.3,3.,2.,3.]
        for axis,(lo,_,hi) in enumerate(AXES):
            if axis==2:continue  # physical continuations apply only through approx_rho
            for bound in [lo,hi]:
                point=base[:];point[axis]=math.nextafter(bound,-math.inf if bound==lo else math.inf)
                row=self.query([point])[0]
                point[axis]=bound
                for value,expected in zip(row[1:3],reference(*point)):
                    self.assertTrue(math.isclose(value,expected,rel_tol=2e-12))
        self.compare([(.05-1e-7,3.,2.,3.),(.05+1e-7,3.,2.,3.)],[1,0])
        for point,label in [((.6,3.,2.,3.),'alpha_s'),((.3,-.1,2.,3.),'muB/T'),
                            ((.3,7.,2.,3.),'muB/T'),((.3,3.,2.,.025),'k/T'),
                            ((.3,3.,2.,70.),'k/T')]:
            self.query([point],error=label)
        # Check the stated epsilon budget, rather than merely nextafter behavior.
        for axis,label in enumerate(['alpha_s','muB/T','M/T','k/T']):
            lo,_,hi=AXES[axis];budget=64*EPS*max(1.,abs(lo),abs(hi))
            for bound,direction in [(lo,-1.),(hi,1.)]:
                point=base[:];point[axis]=bound+direction*.5*budget
                row=self.query([point],mode='direct')[0]
                point[axis]=bound
                for value,expected in zip(row[1:3],table_value(*point)):
                    self.assertTrue(math.isclose(value,expected,rel_tol=2e-12))
                point[axis]=bound+direction*2*budget
                self.query([point],mode='direct',error=label)
        # A direct interpolation request never applies continuation formulas.
        for axis,label in enumerate(['alpha_s','muB/T','M/T','k/T']):
            for bound,step in [(AXES[axis][0],-1e-7),(AXES[axis][-1],1e-7)]:
                point=base[:];point[axis]=bound+step
                self.query([point],mode='direct',error=label)

    def test_nonfinite_and_unphysical_inputs(self):
        for value in [math.nan,math.inf,-math.inf]:
            for axis in range(4):
                point=[.3,3.,2.,3.];point[axis]=value
                self.query([point],error='finite')
        for a in [.025,.3]:
            for m in [.15,35.]:
                self.query([(a,7.,m,3.)],error='muB/T')
                self.query([(a,3.,m,70.)],error='k/T')
        self.query([(-.1,3.,2.,3.)],error='alpha_s')
        self.query([(.3,3.,2.,0.)],error='k/T')
        self.query([(-1.,3.,.3,3.)],mode='raw',error='omega/T')
        self.assertEqual(self.query([(1.,3.,.3,3.)],mode='raw')[0],[-1.,0.,0.,0.])

    def test_running_scale_interpolation_and_domain(self):
        for scale in [1.9,2.,3.,100.,math.nextafter(1.9,-math.inf),math.nextafter(100.,math.inf)]:
            row=self.query([(scale,)],mode='line')[0]
            expected=.5-.003*min(max(scale,1.9),100.)
            self.assertTrue(math.isclose(row[1],expected,rel_tol=2e-14))
        for boundary,direction in [(1.9,-1.),(100.,1.)]:
            budget=64*EPS*100
            self.assertTrue(math.isclose(self.query([(boundary+direction*.5*budget,)],mode='line')[0][1],
                                         .5-.003*boundary,rel_tol=2e-14))
            self.query([(boundary+direction*2*budget,)],mode='line',error='Q/Lambda')
        for scale in [1.,101.,math.nan,math.inf]:self.query([(scale,)],mode='line',error='Q/Lambda')

    def test_dimensionful_fixed_and_running_rates(self):
        for running in [0,1]:
            a,b,m,k,t,ml=.3,3.,2.,3.,.3,.0005109895
            row=self.query([(a,b,m,k,t,ml,running)],mode='rate')[0]
            scale=t*math.sqrt(m*m+4*math.pi**2+b*b/9)/.343
            selected_a=.5-.003*scale if running else a
            rho=reference(selected_a,b,m,k)
            physical_mass=m*t;x=(ml/physical_mass)**2
            pref=(1+2*x)*math.sqrt(1-4*x)*(2/3)*.19733**-4*(1/137.035999)**2
            factor=pref/math.expm1(math.hypot(m,k))*t*t/(3*math.pi**3*physical_mass**2)
            for value,expected in zip(row[1:],[factor*(2*rho[0]+rho[1]),factor*rho[0],factor*rho[1]]):
                self.assertTrue(math.isclose(value,expected,rel_tol=2e-12))
        # A scale inside the coupling table may still produce unsupported alpha_s.
        original=self.coupling.read_text()
        self.coupling.write_text('# scale unused alpha\n# fixture\n1.9 0 .7\n100 0 .7\n')
        try:self.query([(.3,3.,2.,3.,.3,.0005,1)],mode='rate',error='alpha_s')
        finally:self.coupling.write_text(original)
        self.query([(.3,3.,2.,3.,10.,.0005,1)],mode='rate',error='Q/Lambda')

    def test_pair_threshold_and_temperature(self):
        for m in [0.,.1,.7-1e-7,.7]:
            self.assertEqual(self.query([(.3,3.,m,3.,.3,.105,0)],mode='rate')[0],[0.,0.,0.,0.])
        self.assertGreater(self.query([(.3,3.,.7+1e-7,3.,.3,.105,0)],mode='rate')[0][1],0.)
        for t in [0.,-.3,math.nan]:self.query([(.3,3.,2.,3.,t,.0005,0)],mode='rate',error='T')
        self.query([(.3,3.,2.,3.,.3,-.1,0)],mode='rate',error='mass')
        self.query([(.3,3.,2.,3.,.3,.0005,2)],mode='rate',error='use_running_coupling')


def plot_samples(rows, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True,exist_ok=True)
    fig,axes=plt.subplots(2,2,figsize=(9,6),layout='constrained',gridspec_kw={'height_ratios':[2,1]})
    for column,kind in enumerate(['mass','coupling']):
        for baryon,color in [(0.,'#0072B2'),(3.,'#D55E00'),(6.,'#009E73')]:
            selected=[r for r in rows if r['muB_T']==baryon and r['k_T']==3. and
                      ((kind=='mass' and r['alpha']==.3 and r['M_T']<=.35) or
                       (kind=='coupling' and r['M_T']==4. and r['alpha']<=.075))]
            key='M_T' if kind=='mass' else 'alpha'
            selected=list({r[key]:r for r in selected}.values());selected.sort(key=lambda r:r[key])
            x=[r[key] for r in selected]
            expected=[2*r['referenceT']+r['referenceL'] for r in selected]
            observed=[2*r['rhoT']+r['rhoL'] for r in selected]
            axes[0,column].plot(x,expected,'-',color=color,label=rf'$\mu_B/T={baryon:g}$')
            axes[0,column].plot(x,observed,'o',color=color,mfc='white',ms=4)
            axes[1,column].plot(x,[(o/e-1)*1e6 for o,e in zip(observed,expected)],'o-',color=color,ms=3)
        boundary=.25 if kind=='mass' else .05
        for ax in axes[:,column]:ax.axvline(boundary,color='0.5',ls=':',lw=1);ax.grid(alpha=.15)
        axes[0,column].set_title('Lower-mass continuation' if kind=='mass' else 'Lower-coupling continuation')
        axes[0,column].set_ylabel(r'$(2\rho_T+\rho_L)/T^2$')
        axes[0,column].legend(fontsize=8)
        axes[1,column].set_ylabel('Executable / reference − 1 [ppm]')
        axes[1,column].set_xlabel(r'$M/T$ ($\alpha_s=0.3$)' if kind=='mass' else r'$\alpha_s$ ($M/T=4$)')
    fig.suptitle('Generated-table continuation checks; k/T = 3\nLines: independent reference; circles: production library')
    for ext in ['png','pdf']:fig.savefig(out/('rate_continuations.'+ext),dpi=180)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--probe',type=Path,required=True)
    parser.add_argument('--data',type=Path,help='Optional CSV of the reference comparisons')
    parser.add_argument('--figures',type=Path,help='Optional PNG/PDF figure; requires Matplotlib')
    args=parser.parse_args();RateTests.probe=args.probe.resolve()
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(RateTests))
    if args.figures and not args.data:args.data=args.figures/'rate_validation.csv'
    if result.wasSuccessful() and args.data:
        import csv
        args.data.parent.mkdir(parents=True,exist_ok=True)
        with args.data.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(RateTests.samples[0]));writer.writeheader();writer.writerows(RateTests.samples)
    if result.wasSuccessful() and args.figures:plot_samples(RateTests.samples,args.figures)
    raise SystemExit(0 if result.wasSuccessful() else 1)
