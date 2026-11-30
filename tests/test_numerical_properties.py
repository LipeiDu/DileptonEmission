"""Analytic moving-cell, decomposition, symmetry and convergence checks.

Only Python's standard library is required. --figures DIR additionally requires
Matplotlib and saves current-code validation figures as PNG and vector PDF.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import struct
import unittest

from test_emission_executable import ExecutableTests, cell, music_bytes


def f32(x):
    return struct.unpack('=f', struct.pack('=f', x))[0]


def rate(energy, mass, temperature):
    """Independent analytic invariant rate, in the executable's fm convention."""
    k = math.sqrt(max(0., energy*energy-mass*mass))
    x, y = energy/temperature, k/temperature
    def logcosh(z):
        return abs(z) + math.log1p(math.exp(-2*abs(z))) - math.log(2.)
    prefactor = (2/3)*(1/137)**2/(2*math.pi**4)/.19733**4
    # All fixtures have strictly positive rest-frame momentum.
    return prefactor / y / math.expm1(x) * (logcosh((x+y)/4)-logcosh((x-y)/4))


def simpson(f, a, b, n):
    h = (b-a)/n
    return h/3 * (f(a)+f(b)+sum((4 if i % 2 else 2)*f(a+i*h) for i in range(1,n)))


def cooling_payload(nt, ne):
    """Midpoint MUSIC samples of T=.4*(.5/tau)^(1/3), unit transverse area."""
    dt, de = f32(2./nt), f32(4./ne)
    tau0, extent = f32(.5+dt/2), f32(2-de/2)
    records = [cell(itau=it, ieta=ie, temperature=.4*(.5/(tau0+it*dt))**(1/3))
               for it in range(nt) for ie in range(ne)]
    header = [tau0, dt, 3, 1., 1., 0, 0, 0, ne, de, extent, 0, 0, 0, 0, 11]
    values = header + [x for row in records for x in row]
    return struct.pack(f'={len(values)}f', *values)


class NumericalTests(unittest.TestCase):
    # Reuse the black-box harness, not its numerical oracle or test methods.
    run_event = ExecutableTests.run_event
    executable: Path
    figure_rows = []

    def close(self, observed, expected, *, rel=8e-6, absolute=0.):
        self.assertTrue(math.isclose(observed, expected, rel_tol=rel, abs_tol=absolute),
                        f'{observed} != {expected}')

    def test_moving_cell_absolute_spectrum(self):
        for ux, uy, uz, ieta in [(0.,0.,0.,2), (.45,.2,0.,2),
                                  (.45,.2,.15,3), (.45,.2,-.15,1)]:
            with self.subTest(flow=(ux,uy,uz), ieta=ieta):
                ux,uy,uz = map(f32,(ux,uy,uz))
                source = cell(ux=ux,uy=uy,uz=uz,ieta=ieta)
                tables = self.run_event(music_bytes([source],deta=.5),
                    overrides=dict(nphi=64,photon_y_i=.35,photon_y_f=.35))
                angular = tables['Total_dilepton_eq_SpMatrix.dat']
                spectra = tables['Total_dilepton_eq_Spvn.dat']
                ut = math.sqrt(1+ux*ux+uy*uy+uz*uz)
                for im in range(3):
                    for ip in range(4):
                        mass,pt,observed = spectra[im*4+ip][:3]
                        def intensity(phi):
                            energy = math.hypot(mass,pt)*(ut*math.cosh(.35-(ieta-2)*.5)
                                - uz*math.sinh(.35-(ieta-2)*.5)) - pt*(ux*math.cos(phi)+uy*math.sin(phi))
                            return .25*.5**2*.5*rate(energy,mass,f32(.3))
                        for row in angular[im*64:(im+1)*64]:
                            self.close(row[ip+1],intensity(row[0]))
                        expected = simpson(intensity,0.,2*math.pi,512)/(2*math.pi)
                        self.close(observed,expected)
                        self.figure_rows.append(dict(kind='moving',x=pt,mass=mass,
                            series=f'eta={(ieta-2)*.5:g}, u=({ux:.2f},{uy:.2f},{uz:.2f})',
                            observed=observed,reference=expected))

    def test_harmonic_rotation(self):
        angle=.47
        base=self.run_event(music_bytes([cell(ux=.55,uy=0.)]),overrides=dict(nphi=64))
        rotated=self.run_event(music_bytes([cell(ux=.55*math.cos(angle),uy=.55*math.sin(angle))]),
                               overrides=dict(nphi=64))
        for suffix in ['Spvn.dat','Spvn_inte.dat']:
            for a,b in zip(base['Total_dilepton_eq_'+suffix],rotated['Total_dilepton_eq_'+suffix]):
                yield_col=2 if suffix=='Spvn.dat' else 1
                self.close(b[yield_col],a[yield_col])
                # Integrated output also contains the order-zero block.
                for n in [1,2]:
                    col=4+4*(n-1) if suffix=='Spvn.dat' else 3+4*n
                    c,s=a[col:col+2]
                    expected=(c*math.cos(n*angle)-s*math.sin(n*angle),
                              s*math.cos(n*angle)+c*math.sin(n*angle))
                    for obs,ref in zip(b[col:col+2],expected):
                        self.close(obs,ref,rel=8e-6,absolute=3e-8)
                    if suffix=='Spvn.dat':
                        self.figure_rows.append(dict(kind='rotation',x=a[1],mass=a[0],
                            series=f'v{n} sine',observed=b[col+1],reference=expected[1]))

    def binned_event(self, *, ny=5, dx=.5, cold=False, differential=True):
        records=[cell(itau=it,ieta=ie,temperature=(.07+.01*it) if cold else t,ux=.45,uy=.2)
                 for it,t in enumerate([.28,.35,.30]) for ie in [1,2,3]]
        return self.run_event(music_bytes(records,dx=dx,deta=.5),overrides=dict(
            differential_flag=int(differential),nTcut=5,n_tau_cut=7,nphi=48,nrapidity=ny,
            photon_y_i=-.4 if ny>1 else 0.,photon_y_f=.4 if ny>1 else 0.))

    def test_temperature_time_bin_closure(self):
        for ny in [1,3,7]:
            tables=self.binned_event(ny=ny)
            if ny==3:
                inclusive_only=self.binned_event(ny=ny,differential=False)
                for key in inclusive_only:
                    self.assertEqual(tables[key],inclusive_only[key],key)
            for channel in ['eq','visc','diff','tot']:
                # Rate process names are part of the public output interface.
                matches=[k for k in tables if k.endswith('dNdydTdtau_'+channel+'.dat')]
                self.assertEqual(len(matches),1)
                prefix=matches[0].split('dNdydTdtau_')[0]
                joint=tables[prefix+'dNdydTdtau_'+channel+'.dat']
                temp=tables[prefix+'dNdydT_'+channel+'.dat']
                time=tables[prefix+'dNdydtau_'+channel+'.dat']
                vn=tables[prefix+'vn_dTdtau_'+channel+'.dat']
                spectrum=tables[prefix+'SpdTdtau_'+channel+'.dat']
                self.assertEqual(len(joint),35)
                self.assertEqual(len(temp),5);self.assertEqual(len(time),7)
                self.assertEqual(len(spectrum),35*3)
                for row in spectrum:self.assertEqual(len(row),6)  # T, tau, four pT values
                inclusive=tables['Total_dilepton_'+channel+'_Spvn_inte.dat']
                for im,row in enumerate(inclusive):
                    for ip in range(4):
                        self.close(sum(spectrum[i*3+im][ip+2] for i in range(35)),
                                   tables['Total_dilepton_'+channel+'_Spvn.dat'][im*4+ip][2],rel=3e-6)
                    for marginal,offset in [(joint,2),(temp,1),(time,1)]:
                        self.close(sum(r[offset+im] for r in marginal),row[1],rel=3e-6)
                    self.figure_rows.append(dict(kind='closure',x=row[0],mass=row[0],series=f'{ny} rapidity '+('node' if ny==1 else 'nodes'),
                        observed=sum(r[2+im] for r in joint)/row[1],reference=1.))
                    for n in [1,2]:
                        for component in [1,2]:
                            reconstructed=sum(y[im+2]*v[2+im*8+(n-1)*4+component]
                                              for y,v in zip(joint,vn))/row[1]
                            self.close(reconstructed,row[2+4*n+component],rel=8e-6,absolute=3e-8)
                    for it,trow in enumerate(temp):
                        self.close(sum(joint[it*7+j][im+2] for j in range(7)),trow[im+1],rel=3e-6)
                    for j,trow in enumerate(time):
                        self.close(sum(joint[it*7+j][im+2] for it in range(5)),trow[im+1],rel=3e-6)
                for i,y in enumerate(joint):
                    for im in range(3):
                        self.assertEqual(spectrum[i*3+im][:2],y[:2])
                        if y[im+2]==0:
                            for n in [0,1]:
                                self.assertEqual(vn[i][2+im*8+n*4+1:2+im*8+n*4+4],[0.,0.,0.])

    def test_binned_harmonics_source_scaling(self):
        base=self.binned_event()
        small=self.binned_event(dx=1e-6)
        for key in base:
            if 'vn_dTdtau_' not in key:continue
            for a,b in zip(base[key],small[key]):
                for x,y in zip(a[2:],b[2:]):self.close(x,y,rel=1e-5,absolute=3e-8)
        cold=self.binned_event(cold=True)
        for key,rows in cold.items():
            if 'vn_dTdtau_' in key:
                for row in rows:
                    for im in range(3):
                        for n in [0,1]:self.assertEqual(row[2+im*8+n*4+1:2+im*8+n*4+4],[0.,0.,0.])

    def convergence(self, axis):
        grids=[8,16,32] if axis=='time' else [4,8,16,32]
        errors=[]
        for count in grids:
            nt,ne=(count,64) if axis=='time' else (64,count)
            tables=self.run_event(cooling_payload(nt,ne),overrides=dict(nphi=8,ETAmax=3))
            worst=0.
            for mass,pt,observed,*_ in tables['Total_dilepton_eq_Spvn.dat']:
                if axis=='time':
                    def integrand(tau):
                        temp=.4*(.5/tau)**(1/3)
                        return tau*sum(rate(math.hypot(mass,pt)*math.cosh(-2+(ie+.5)*4/64),mass,temp)
                                       for ie in range(64))*4/64
                    ref=simpson(integrand,.5,2.5,256)
                    refined=simpson(integrand,.5,2.5,512)
                else:
                    def integrand(eta):
                        return sum((.5+(it+.5)*2/64)*rate(math.hypot(mass,pt)*math.cosh(eta),
                                   mass,f32(.4*(.5/(.5+(it+.5)*2/64))**(1/3))) for it in range(64))*2/64
                    ref=simpson(integrand,-2,2,256)
                    refined=simpson(integrand,-2,2,512)
                self.close(ref,refined,rel=1e-7)
                worst=max(worst,abs(observed/refined-1))
                self.figure_rows.append(dict(kind='convergence_'+axis,x=count,mass=mass,
                    series=f'M={mass:g}, pT={pt:.3f}',observed=observed,reference=refined))
            errors.append(worst)
        self.assertLess(errors[-1],errors[0]/6,(axis,errors))
        self.assertLess(errors[-1],.002,(axis,errors))

    def test_midpoint_time_convergence(self):
        self.convergence('time')

    def test_source_rapidity_convergence(self):
        self.convergence('rapidity')


def figures(rows, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True,exist_ok=True)
    with (out/'validation.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    panels=[('moving','Moving-cell spectrum','pT [GeV]'),('rotation','Rotation of signed harmonics','pT [GeV]'),
            ('closure','Temperature/time yield closure','M [GeV]'),
            ('convergence_time','Midpoint time refinement','Time samples'),
            ('convergence_rapidity','Source-rapidity refinement','Rapidity samples')]
    for kind,title,xlabel in panels:
        fig,ax=plt.subplots(figsize=(7,4.4),layout='constrained')
        selected=[r for r in rows if r['kind']==kind]
        if kind.startswith('convergence'):
            # Show the worst pT error at each mass and grid size.
            grouped={}
            for row in selected:
                key=(row['mass'],row['x'])
                if key not in grouped or abs(row['observed']/row['reference']-1)>abs(grouped[key]['observed']/grouped[key]['reference']-1):
                    grouped[key]=row
            selected=[dict(row,series=f"M={row['mass']:g} GeV (max over pT)") for row in grouped.values()]
        series=sorted(set(r['series'] for r in selected))
        # A common mass slice keeps the moving-cell and rotation examples legible.
        if kind in ['moving','rotation']:selected=[r for r in selected if abs(r['mass']-.8)<1e-5]
        for name in series:
            data=sorted([r for r in selected if r['series']==name],key=lambda r:r['x'])
            if not data:continue
            x=[r['x'] for r in data]
            if kind.startswith('convergence'):
                ax.loglog(x,[max(abs(r['observed']/r['reference']-1),1e-12) for r in data],'o-',ms=3,label=name)
            elif kind=='closure':
                # Four output channels coincide; plot one copy per x.
                data=list({r['x']:r for r in data}.values());x=[r['x'] for r in data]
                ax.plot(x,[(r['observed']-1)*1e6 for r in data],'o-',label=name)
            else:
                line=ax.plot(x,[r['reference'] for r in data],'-',label=name)[0]
                ax.plot(x,[r['observed'] for r in data],'o',mfc='white',color=line.get_color())
        ax.set(xlabel=xlabel,title=title)
        ax.set_ylabel('Absolute relative error' if kind.startswith('convergence') else
                      'Bin sum / inclusive − 1 [ppm]' if kind=='closure' else
                      'Signed sine component' if kind=='rotation' else r'$dN/(2\pi p_T dp_T M dM dy)$')
        if kind=='moving':ax.set_yscale('log')
        if kind in ['moving','rotation']:
            ax.set_title(title+'\nM = 0.8 GeV; lines: reference, circles: executable',fontsize=11)
        ax.grid(alpha=.2);ax.legend(fontsize=7,ncol=2 if len(series)>6 else 1)
        for ext in ['png','pdf']:fig.savefig(out/(kind+'.'+ext),dpi=180)
        plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--figures',type=Path)
    args=parser.parse_args()
    NumericalTests.executable=args.executable.resolve()
    if not NumericalTests.executable.is_file():parser.error('--executable must name a compiled executable')
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(NumericalTests))
    if result.wasSuccessful() and args.figures:figures(NumericalTests.figure_rows,args.figures.resolve())
    raise SystemExit(0 if result.wasSuccessful() else 1)
