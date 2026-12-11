"""Run independent, serial validation in a new output directory. All inputs are local to this source bundle."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
SRC=HERE/'src'
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('profile',choices=['all','clocks','line','tags','reflection','causal'])
parser.add_argument('output',type=Path,help='new directory for observations, inversions, and transcripts')
args=parser.parse_args()
out=args.output.resolve()
out.mkdir(parents=True,exist_ok=False)
env=os.environ.copy()
env.pop('PYTHONPATH',None)
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):env[k]='1'
env['PYTHONDONTWRITEBYTECODE']='1'
receipts=[]

def step(name,script,*items):
    dest=out/name
    dest.mkdir()
    inputs=[str(dest) if i=='@' else str(i) for i in items]
    com=[sys.executable,str(SRC/(script+'.py'))]+inputs
    print(name,flush=True)
    with (dest/'stdout.txt').open('x') as log:
        p=subprocess.run(com,cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT)
    log=(dest/'stdout.txt').read_bytes()
    if p.returncode or b'PASS' not in log:
        raise RuntimeError(f'{name} failed; read {dest}/stdout.txt')
    receipts.append({'step':name,'script':script+'.py','stdout_sha256':hashlib.sha256(log).hexdigest()})
    return dest

def clocks():
    ref=out/'source'/'reference.json'
    step('source','exact_preparation',HERE/'inputs'/'source-seed.json',ref)
    step('late','critical_survival',ref,'.01','1e-4','1e-8')
    step('coefficient','survival_constant',ref)
    step('early','early_arrival',ref,'.01','1e-4','1e-8')
    step('caps','survival_finite',ref,'5','10','15','20')
    step('arrival','arrival_lower',ref,'5','10','15','20')
    step('independent_quadrature','survival_replay',ref)
    step('impact','survival_uncertain',ref,'1e-6,0','1e-8,0','0,1e-5')
    step('robust','robust_survival',ref,'1e-6','0','10','15','20')
    step('remote','external_clock',ref,'10','20','30','40')
    step('remote_uncertain','remote_source_clock',ref,'1e-6','1e-5','10','20','30','40')
    step('smooth_control','smooth_dwell',ref,out/'smooth_control'/'histories.csv','.03','.01','.003','.001')

def line():
    f=step('signals','line_signal_forward','@')
    g=step('inverse','line_signal_inverse',f,'@')
    step('signals_score','line_signal_score',f,g)
    fw=step('rigorous_signal','line_cert_forward','@','2048')
    inv=step('finite_inverse','line_cert_inverse',fw/'line_bins.json','@','4','2','1')
    step('finite_score','line_cert_score',fw/'withheld_truth.json',inv)
    step('pressure_modulus','spectral_bump','.0025','.00125','.000625')
    step('scale_alias','line_scale_alias','1.0002','2048')
    step('pressure_alias','reflected_pressure_alias')

def tags():
    two=step('two_tag_data','sector_observations','@')
    step('two_tag_classes','sector_inverse',two)
    for case,cap in [('bi99','.006'),('bi90','.06')]:
        step('decline_'+case,'two_tag_decline',two/(case+'.json'),'0','1e-5')
        step('source_error_'+case,'decline_uncertainty',two/(case+'.json'),cap,'1e-5','1e-6','1e-6','1e-6','1e-5','3')
    f=step('sparse_data','tag_pressure_forward','@','128')
    ch=step('sparse_pressure','tag_pressure_chain',f,'@','32','16','8','4','2','1')
    step('sparse_score','tag_pressure_score',f,ch)
    noisy=step('sparse_noise','tag_pressure_noise',f,'@','1e-5')
    step('sparse_dual','tag_pressure_cones',noisy/'A_observed.json','1','32')

def reflection():
    fw=step('constant_spectrum','relative_reflection_forward','@','4096')
    inv=step('constant_inverse','relative_reflection_inverse',fw/'observed.json','@')
    step('constant_score','relative_reflection_score',fw/'truth.json',inv/'inferred.json')
    blind=step('strip_constant','relative_reflection_unmark',fw/'observed.json','@')
    step('unmarked_constant','relative_reflection_scan',blind/'relative.json','@','1.25','.0004')
    fw=step('variable_spectrum','reversible_line_forward','@','8192')
    inv=step('variable_inverse','reversible_line_inverse',fw/'observed.json','@')
    step('variable_score','reversible_line_score',fw/'truth.json',inv/'inferred.json')
    blind=step('unmarked_variable','reversible_public_input',fw/'observed.json','@')
    inv=step('timing_only','reversible_clock_inverse',blind/'record.json','@')
    step('timing_score','reversible_line_score',fw/'truth.json',inv/'result.json',blind/'withheld_turn.json')
    fin=step('finite_receivers','finite_receiver_forward',fw/'observed.json',fw/'truth.json','@')
    for name in ('near','far'):
        inv=step('finite_'+name,'finite_receiver_inverse',fin/(name+'.json'),'@')
        step('finite_score_'+name,'reversible_line_score',fw/'truth.json',inv/'inferred.json')
    step('hysteresis','hysteresis_alias','.01','.005','.0025')
    f=step('directions','view_pairs_forward','@')
    for name in ('oblique','narrow'):
        inv=step('view_'+name,'view_pairs_inverse',f/(name+'.json'),'@')
        step('view_score_'+name,'view_pairs_score',f/(name+'_truth.json'),inv/'inferred.json')
    f=step('five_pulse','turn_samples_forward','@')
    inv=step('turn_stiffness','turn_samples_inverse',f/'observed.json','@')
    step('turn_stiffness_score','turn_samples_score',f/'truth.json',inv/'inferred.json')

def causal():
    f=step('five_emission_pairs','causal_tags_forward','@','0','five')
    inv=step('five_with_radii','causal_tags_inverse',f/'observed.json','@')
    step('five_radii_score','causal_tags_score',f/'truth.json',inv/'inferred.json')
    separate=step('five_separate_bounds','causal_tags_inverse',f/'optical.json','@')
    step('five_separate_score','causal_tags_score',f/'truth.json',separate/'inferred.json')
    inv=step('five_joint','causal_correlated',f/'optical.json','@')
    step('five_joint_score','causal_tags_score',f/'truth.json',inv/'inferred.json')
    replay=step('five_clock_replay','five_proper_replay',f/'optical.json','0','@')
    step('five_travel','causal_flight_check',f/'optical.json',inv/'inferred.json','@')
    raw=step('full_receiver','full_phase_forward','@','512')
    phases=step('full_receiver_inverse','full_phase_inverse','inverse',raw/'spectrum.json','@','48')
    step('full_receiver_score','full_phase_inverse','score',f/'truth.json',phases/'inferred.json')
    step('bounded_drift','line_drift_budget',f/'optical.json','@')
    step('phase_material','phase_mixture')
    step('spectral_breaks','spectral_jumps')
    step('smooth_piece_guard','curvature_guard')
    marks=step('crop_features','curvature_pairing','inverse',raw/'spectrum.json','@')
    step('crop_feature_score','curvature_pairing','score',replay/'truth.json',marks/'result.json')
    cert=step('crop_certified','certified_registration','inverse',raw/'spectrum.json','@')
    step('crop_certified_score','certified_registration','score',replay/'truth.json',cert/'result.json')
    scan=step('crop_global','full_center_scan','inverse',raw/'spectrum.json','@','.000015')
    step('crop_global_score','full_center_scan','score',replay/'truth.json',scan/'centers.json')
    step('variable_geometry_known_radius','variable_geometry_alias','@','known_b')
    step('variable_geometry_known_mass','variable_geometry_alias','@','known_M')
    step('smooth_switch','smooth_corner','.012','.006','.003')
    f=step('six_emission_pairs','causal_tags_forward','@','0','six')
    inv=step('six_gap','six_tag_gap','inverse',f/'optical.json','@')
    step('six_gap_score','six_tag_gap','score',f/'truth.json',inv/'inferred.json')
    for w in ('001','01','05'):
        f=step('near_saturated_'+w,'causal_tags_forward','@','.'+w)
        inv=step('near_inverse_'+w,'near_saturation_cover','scan',f/'optical.json','@')
        step('near_alias_'+w,'near_saturation_cover','audit',f/'truth.json',inv/'result.json')

for name,fn in [('causal',causal),('reflection',reflection),('clocks',clocks),('line',line),('tags',tags)]:
    if args.profile in ('all',name):fn()
versions={k:importlib.metadata.version(k) for k in ('python-flint','numpy','scipy','mpmath')}
manifest={'python':sys.version,'versions':versions,'profile':args.profile,'passed':receipts}
(out/'run.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('PASS all requested steps in the standalone bundle',len(receipts),versions)
