"""Reject malformed MUSIC streams and local-rate files with explicit diagnostics."""
from __future__ import annotations
import argparse
import itertools
import math
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest
from test_emission_executable import ExecutableTests,cell,music_bytes
from test_rate_tables import table_value


def binary(header,records):
    values=header+[v for row in records for v in row]
    return struct.pack(f'={len(values)}f',*values)


def base_header():return list(struct.unpack('=16f',music_bytes([cell()])[:64]))


class InputTests(unittest.TestCase):
    run_event=ExecutableTests.run_event
    executable:Path
    probe:Path

    def test_header_dimensions_flags_and_finiteness(self):
        cases=[]
        for index in range(16):
            h=base_header();h[index]=math.nan;cases.append((h,'nonfinite'))
        for index in [2,8]:
            for value in [0.,-1.,2.5,1e30]:
                h=base_header();h[index]=value;cases.append((h,'grid dimensions'))
        for index in [1,3,9]:
            h=base_header();h[index]=0.;cases.append((h,'spacings'))
        h=base_header();h[0]=-1.;cases.append((h,'proper time'))
        for index in [11,12,13,14]:
            h=base_header();h[index]=.5;cases.append((h,'optional-field flags'))
        for value in [10.,11.5,1e30]:
            h=base_header();h[15]=value;cases.append((h,'record length'))
        for h,message in cases:
            with self.subTest(header=h,message=message):self.run_event(binary(h,[cell()]),success=False,error_text=message)

    def test_partial_float_bytes_are_rejected(self):
        valid=music_bytes([cell()])
        for count in [1,2,3]:
            with self.subTest(extra_bytes=count):
                self.run_event(valid+b'\x01'*count,success=False,error_text='truncated cell record')
        for count in [1,2,3]:
            self.run_event(valid[:-count],success=False,error_text='truncated cell record')

    def test_invalid_cell_indices(self):
        for index in range(4):
            for value in [-1.,.5,float(2**31), (3. if index in [1,2] else 5. if index==3 else math.nan)]:
                row=cell();row[index]=value
                with self.subTest(field=index,value=value):
                    self.run_event(music_bytes([row]),success=False,error_text='nonfinite' if math.isnan(value) else 'cell index')

    def test_nonfinite_cell_values_and_negative_temperature(self):
        for index in range(4,11):
            for value in [math.nan,math.inf,-math.inf]:
                row=cell();row[index]=value
                with self.subTest(field=index,value=value):self.run_event(music_bytes([row]),success=False,error_text='nonfinite')
        self.run_event(music_bytes([cell(temperature=-.1)]),success=False,error_text='negative cell temperature')

    def test_optional_payloads_and_valid_limiting_cells(self):
        header=base_header();header[11:15]=[1,1,1,1];header[15]=22
        row=cell()+[0.,.1]+[0.]*9
        self.run_event(binary(header,[row]))
        for index in range(11,22):
            bad=row[:];bad[index]=math.nan
            with self.subTest(field=index):self.run_event(binary(header,[bad]),success=False,error_text='nonfinite')
        # Spatial four-velocity components are not restricted to magnitude < 1.
        self.run_event(music_bytes([cell(ux=2.,uy=.4)]))
        tables=self.run_event(music_bytes([cell(temperature=0.)]))
        self.assertTrue(all(row[2]==0. for row in tables['Total_dilepton_eq_Spvn.dat']))

    def test_grid_counts_and_kinematic_ranges(self):
        for name in ['nm','np','nphi','nrapidity','norder']:
            for value in [0,-1,2.5]:
                with self.subTest(name=name,value=value):
                    self.run_event(overrides={name:value},success=False,
                                   error_text=f'{name} must be an integer')
        for overrides in [dict(photon_q_f=.4),dict(photon_q_i=-2,photon_q_f=-1),
                          dict(photon_phi_q_f=0),
                          dict(photon_y_i=1,photon_y_f=0),
                          dict(nrapidity=3,photon_y_i=0,photon_y_f=0),
                          dict(dilepton_mass_f=.4),
                          dict(dilepton_mass_i=-1,dilepton_mass_f=-.4),
                          dict(use_logarithmic_mass_grid=1,dilepton_mass_i=0)]:
            with self.subTest(**overrides):
                self.run_event(overrides=overrides,success=False,error_text='kinematic ranges')
        self.run_event(overrides={"ETAmax":-1}, success=False,
                       error_text="ETAmax must be nonnegative")
        self.assertNotIn("hydro_T_max", self.last_log)
        for name, values, message in [
            ('dilepton_emission_rate', [2.5, 3], 'must be 0, 1 or 2'),
            ('differential_flag', [0.5, 2, 10], 'must be 0 or 1'),
            ('hydro_flag', [1, 2.5], 'must be 2'),
        ]:
            for value in values:
                with self.subTest(name=name, value=value):
                    self.run_event(overrides={name:value}, success=False,
                                   error_text=f'{name} {message}')

    def test_on_off_switches_accept_only_zero_or_one(self):
        for name in ['turn_on_muB','turn_off_transverse_flow','test_code_flag',
                     'use_logarithmic_mass_grid','include_shearvisc_deltaf',
                     'include_baryondiff_deltaf','use_running_coupling']:
            for value in [2,.5,-1]:
                with self.subTest(name=name,value=value):
                    self.run_event(overrides={name:value},success=False,
                                   error_text=f'{name} must be 0 or 1')

    def test_turn_on_muB_removes_muB_from_rate_only(self):
        # LO rate (selector 1) depends on muB. Constant test cells keep T above
        # the switching curve for both muB values used here.
        settings=dict(dilepton_emission_rate=1,test_code_flag=1,T_test=.25,nm=2,np=3)
        def spectrum(**extra):
            rows=self.run_event(overrides=dict(settings,**extra))['Total_dilepton_eq_Spvn.dat']
            return [row[2] for row in rows]
        without=spectrum(turn_on_muB=0,muB_test=.3)
        zero=spectrum(turn_on_muB=1,muB_test=0.)
        finite=spectrum(turn_on_muB=1,muB_test=.3)
        for a,b,c in zip(without,zero,finite):
            self.assertTrue(math.isclose(a,b,rel_tol=1e-12))
            self.assertFalse(math.isclose(a,c,rel_tol=1e-3))

    def test_decomposition_bin_counts_checked_before_hydro_input(self):
        for name in ['nTcut','n_tau_cut']:
            for value in [1,0,-1,2.5,1e7]:
                with self.subTest(name=name,value=value):
                    self.run_event(overrides={'differential_flag':1,name:value},
                                   success=False,error_text='nTcut >= 2 and n_tau_cut >= 2')
                    self.assertNotIn('hydro_T_max',self.last_log)
        # Inclusive spectra agree with the counts omitted or out of range.
        inclusive = self.run_event()
        self.assertEqual(inclusive, self.run_event(overrides={'nTcut':-1, 'n_tau_cut':1e20}))
        self.assertNotIn('[parameters]: warning', self.last_log)

    @unittest.skipIf(hasattr(os,'geteuid') and os.geteuid()==0,'permissions do not apply to root')
    def test_unwritable_results_directory_fails(self):
        """A run whose outputs cannot be written must not report success."""
        with tempfile.TemporaryDirectory(prefix='dilepton-readonly-') as tmp:
            root=Path(tmp);results=root/'results';results.mkdir()
            (results/'evolution_all_xyeta.dat').write_bytes(music_bytes([cell()]))
            (root/'parameters.dat').write_bytes((Path(__file__).parent/'fixtures/parameters.dat').read_bytes())
            settings=dict(dilepton_emission_rate=0,differential_flag=0,nm=2,np=3,nphi=8,
                          photon_q_i=.4,photon_q_f=1.4,dilepton_mass_i=.4,dilepton_mass_f=1.2,
                          use_logarithmic_mass_grid=0,turn_on_muB=0)
            results.chmod(0o555)
            try:
                proc=subprocess.run([str(self.executable),*(f'{k}={v}' for k,v in settings.items())],
                                    cwd=root,env=dict(os.environ,OMP_NUM_THREADS='1'),
                                    capture_output=True,text=True,timeout=30)
            finally:
                results.chmod(0o755)
            log=proc.stdout+proc.stderr
            self.assertNotEqual(proc.returncode,0,log)
            self.assertIn('[output]: failed to write results/Total_dilepton_',log)

    def test_single_mass_sample(self):
        reference=self.run_event()['Total_dilepton_eq_Spvn.dat']
        for log_grid in [0,1]:
            with self.subTest(log_grid=log_grid):
                rows=self.run_event(overrides=dict(nm=1,use_logarithmic_mass_grid=log_grid))
                rows=rows['Total_dilepton_eq_Spvn.dat']
                self.assertEqual(len(rows),4)
                for row,expected in zip(rows,reference[:4]):
                    self.assertEqual(row[0],.4)
                    self.assertTrue(math.isclose(row[2],expected[2],rel_tol=3e-6))

    def test_unused_parameter_names_are_reported(self):
        reference = self.run_event()
        self.assertNotIn('[parameters]: warning',self.last_log)  # legacy fixture keys accepted
        legacy = self.run_event(overrides={'neta':-1, 'eta_i':3, 'eta_f':0})
        self.assertEqual(reference, legacy)
        self.assertNotIn('[parameters]: warning', self.last_log)
        self.run_event(overrides={'ETAMAXX':3})
        self.assertIn("parameter 'etamaxx' is not used",self.last_log)

    def test_nlo_ignored_correction_flags_are_reported(self):
        self.rate_file(overrides={})
        self.assertNotIn('are ignored',self.last_log)
        self.rate_file(overrides={'include_shearvisc_deltaf':1})
        self.assertIn('include_shearvisc_deltaf and include_baryondiff_deltaf are ignored',self.last_log)

    def test_shipped_parameters_run_mid_and_forward_cells(self):
        """The distributed parameters.dat completes for cells that leave the k/T table."""
        axes=((.05,.55),(0.,6.),(.25,30.),(.05,65.))
        rows=[' '.join(format(v,'.17g') for v in (*p,*table_value(*p))) for p in itertools.product(*axes)]
        shipped=Path(__file__).resolve().parents[1]/'parameters.dat'
        for ieta in [2,4]:  # eta_s = 0 and 2
            with self.subTest(ieta=ieta), tempfile.TemporaryDirectory(prefix='dilepton-shipped-') as tmp:
                root=Path(tmp);(root/'ph_rates').mkdir();(root/'results').mkdir()
                (root/'ph_rates/rate_QGP_NLO_total_eqrate.dat').write_text('# spectral table\n'+'\n'.join(rows)+'\n')
                (root/'ph_rates/table_Coupling_clipped.dat').write_text('# scale unused alpha\n# fixture\n1.9 0 .4\n5 0 .3\n100 0 .2\n')
                (root/'results/evolution_all_xyeta.dat').write_bytes(music_bytes([cell(temperature=.2,ieta=ieta)]))
                (root/'parameters.dat').write_bytes(shipped.read_bytes())
                # Reduce only the grid counts. Use the shipped output and rate settings.
                proc=subprocess.run([str(self.executable),'np=8','nphi=8','nm=4'],
                                    cwd=root,env=dict(os.environ,OMP_NUM_THREADS='1',OMP_DYNAMIC='FALSE'),
                                    capture_output=True,text=True,timeout=30)
                log=proc.stdout+proc.stderr
                self.assertEqual(proc.returncode,0,log)
                self.assertNotIn('[parameters]: warning',log)
                values=[float(x) for x in (root/'results/Total_dilepton_eq_Spvn_inte.dat').read_text().split()]
                self.assertTrue(values and all(math.isfinite(v) for v in values))

    def rate_file(self,*,spectral=None,coupling=None,error=None,missing=None,overrides=None):
        axes=((.05,.55),(0.,6.),(.25,30.),(.05,65.))
        rows=[' '.join(format(v,'.17g') for v in (*p,*table_value(*p))) for p in itertools.product(*axes)]
        default_spectral='# spectral table\n'+'\n'.join(rows)+'\n'
        default_coupling='# scale unused alpha\n# fixture\n1.9 0 .4\n5 0 .3\n100 0 .2\n'
        with tempfile.TemporaryDirectory(prefix='dilepton-input-table-') as tmp:
            root=Path(tmp);rates=root/'ph_rates';rates.mkdir()
            table=rates/'rate_QGP_NLO_total_eqrate.dat';rg=rates/'table_Coupling_clipped.dat'
            table.write_text(default_spectral if spectral is None else spectral)
            rg.write_text(default_coupling if coupling is None else coupling)
            if missing=='spectral':table.unlink()
            if missing=='coupling':rg.unlink()
            if overrides is None:
                command=[str(self.probe),str(Path(__file__).parent/'fixtures/parameters.dat'),str(table),str(rg)]
            else:
                (root/'results').mkdir()
                (root/'results/evolution_all_xyeta.dat').write_bytes(music_bytes([cell()]))
                (root/'parameters.dat').write_bytes((Path(__file__).parent/'fixtures/parameters.dat').read_bytes())
                settings=dict(dilepton_emission_rate=2,use_running_coupling=0,alpha_s=.3,
                              test_code_flag=0,differential_flag=0,turn_on_muB=0,
                              nm=3,np=4,nphi=8,nrapidity=1,norder=3,
                              photon_y_i=0,photon_y_f=0,photon_q_i=.4,photon_q_f=1.4,
                              dilepton_mass_i=.4,dilepton_mass_f=1.2,
                              include_shearvisc_deltaf=0,include_baryondiff_deltaf=0)
                settings.update(overrides)
                command=[str(self.executable),*(f'{k}={v}' for k,v in settings.items())]
            proc=subprocess.run(command,cwd=root,input='rho sample .3 3 2 3\n',
                                env=dict(os.environ,OMP_NUM_THREADS='1',OMP_DYNAMIC='FALSE'),
                                capture_output=True,text=True,timeout=10)
            self.last_log=proc.stdout+proc.stderr
            if error:
                self.assertNotEqual(proc.returncode,0,proc.stdout+proc.stderr)
                self.assertIn(error,proc.stderr,proc.stdout+proc.stderr)
            else:
                self.assertEqual(proc.returncode,0,proc.stdout+proc.stderr)
                if overrides is not None:
                    return {f.name:[[float(x) for x in line.split()] for line in f.read_text().splitlines() if line.strip()]
                            for f in (root/'results').glob('*.dat') if f.name!='evolution_all_xyeta.dat'}
        return rows

    def test_nlo_momentum_policy_executable_configuration(self):
        strict=self.rate_file(overrides={})
        linear=self.rate_file(overrides={'nlo_momentum_extrapolation':1})
        self.assertEqual(strict,linear)  # Policy has no effect inside the table.
        for lower,upper in [(0.0001,.001),(25.,26.)]:
            config=dict(photon_q_i=lower,photon_q_f=upper)
            self.rate_file(overrides=config,error='k/T')
            values=self.rate_file(overrides=dict(config,nlo_momentum_extrapolation=1))
            # The public output retains physical polarization components.
            for total,components in zip(values['Total_dilepton_eq_Spvn_inte.dat'],
                                         values['Total_dilepton_eq_TL_Sp_inte.dat']):
                self.assertGreater(total[1],0)
                self.assertTrue(math.isclose(total[1],2*components[1]+components[2],rel_tol=2e-6))

    def test_nlo_momentum_policy_selector_validation(self):
        for value in [-1,.5,2]:
            with self.subTest(policy=value):
                self.rate_file(overrides={'nlo_momentum_extrapolation':value},
                               error='nlo_momentum_extrapolation must be 0 or 1')

    def test_numeric_parameter_assignments(self):
        for value in [math.nan,math.inf,'bad','1x','','1e999','1e-999','1 2']:
            with self.subTest(value=value):
                self.rate_file(overrides={'nlo_momentum_extrapolation':value},
                               error='invalid numeric value for nlo_momentum_extrapolation')
        # Scientific notation and trailing comments remain accepted.
        self.rate_file(overrides={'nlo_momentum_extrapolation':'1e0 # linear'})

    def test_spectral_grid_shape_order_and_duplicates(self):
        rows=self.rate_file()
        for mutate,message in [(lambda r:r[:-1],'inconsistent four-dimensional grid'),
                               (lambda r:r+[r[-1]],'inconsistent four-dimensional grid'),
                               (lambda r:r[:-2]+[r[-1],r[-2]],'row order/coordinates'),
                               (lambda r:r[:7]+[r[6]]+r[8:],'row order/coordinates')]:
            self.rate_file(spectral='# header\n'+'\n'.join(mutate(rows))+'\n',error=message)
        for axis,lower in [(0,.05),(2,.25),(3,.05)]:
            negative=[]
            for row in rows:
                values=list(map(float,row.split()))
                if values[axis]==lower:values[axis]=-lower
                negative.append(' '.join(map(str,values)))
            self.rate_file(spectral='# header\n'+'\n'.join(negative),error='axes must be positive')
        self.rate_file(spectral='\n'.join(rows)+'\n',error='missing comment header')
        self.rate_file(missing='spectral',error='unable to open')

    def test_spectral_numeric_rows_and_comments(self):
        rows=self.rate_file()
        for tail,message in [(' '.join(rows[-1].split()[:-1]),'incomplete numeric row'),
                             (rows[-1]+' 9','too many columns'),
                             (' '.join(rows[-1].split()[:-1]+['nan']),'nonfinite'),
                             (' '.join(rows[-1].split()[:-1]+['inf']),'nonfinite'),
                             (' '.join(rows[-1].split()[:-1]+['bad']),'malformed numeric row'),
                             (' '.join(rows[-1].split()[:-1]+['.2\x00junk']),'malformed numeric row')]:
            self.rate_file(spectral='# header\n'+'\n'.join(rows[:-1])+'\n'+tail,error=message)
        self.rate_file(spectral='# header\n\n# note\n'+'\n'.join(row+' # finite sample' for row in rows))

    def test_running_coupling_rows_and_domain(self):
        header='# scale unused alpha\n# fixture\n'
        for body,message in [('1.9 0 .4\n5 0 .3\n100 0','incomplete numeric row'),
                             ('1.9 0 .4\n5 0 .3\n100 0 .2 4','too many columns'),
                             ('1.9 0 .4\n5 0 nan','nonfinite'),
                             ('1.9 0 .4\n5 0 inf','nonfinite'),
                             ('1.9 0 .4\n5 0 x','malformed numeric row'),
                             ('1.9 0 .4\n1.9 0 .3','strictly increasing'),
                             ('5 0 .4\n1.9 0 .3','strictly increasing'),
                             ('-1 0 .4\n5 0 .3','scales must be positive'),
                             ('1.9 0 -.4\n5 0 .3','values nonnegative'),
                             ('1.9 0 .4','at least two coupling rows')]:
            with self.subTest(body=body):self.rate_file(coupling=header+body,error=message)
        self.rate_file(coupling='1.9 0 .4\n5 0 .3\n100 0 .2\n',error='missing comment header')
        self.rate_file(missing='coupling',error='unable to open')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--probe',type=Path,required=True)
    args=parser.parse_args();InputTests.executable=args.executable.resolve();InputTests.probe=args.probe.resolve()
    result=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(InputTests))
    raise SystemExit(0 if result.wasSuccessful() else 1)
