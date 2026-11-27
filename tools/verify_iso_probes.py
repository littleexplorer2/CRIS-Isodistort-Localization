"""Independently audit frozen ISO dossiers and finite native probe observations.

Checks provenance and mathematical invariants; does not implement IR or subgroup
solvers and does not upgrade finite probes to full semantic correctness.
"""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import struct
from verify_space_group_decode import matrix as mat3, product as mul3, homogeneous, select_records

ROOT=Path(__file__).resolve().parents[1]
CASE=ROOT/'evidence/native/iso-semantics-20261023'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text(encoding='utf-8'))
def require(condition,message):
    if not condition:raise ValueError(message)


def identity_digest(dimension):
    require(1<=dimension<=48,'Invalid representation dimension')
    return hashlib.sha256(struct.pack('<2304d',*(1. if r==c and r<dimension else 0. for c in range(48) for r in range(48)))).hexdigest()


def verify_identity(metadata,observations):
    expected={r['pointer']:r for r in metadata['records']}
    rows=observations['records']
    require(len(rows)==len(expected) and len({r['pointer'] for r in rows})==len(expected),'Missing or duplicate IR records')
    for r in rows:
        require(r['pointer'] in expected,'Unexpected pointer')
        require(all(r[k]==v for k,v in expected[r['pointer']].items()),'IR record identity mismatch')
        require(r['error_matrix']==r['error_trace']==0,'Native representation error')
        require(r['trace']==r['dimension'],'Character identity failed')
        # Recompute the complete 48x48 byte digest, including zero padding.
        # This independently rejects hidden NaN/infinity regardless of max().
        require(r['matrix_48x48_sha256']==identity_digest(r['dimension']),'Matrix is not the exact padded identity')
    return {'records':len(rows),'dimensions':dict(sorted(Counter(r['dimension'] for r in rows).items())),
            'space_groups':len({r['space_group'] for r in rows}),
            'identity_point_indices':sorted({r['operation'][4] for r in rows}),
            'matrix_comparison':'Exact IEEE754 byte digest, no numerical tolerance'}


def verify_run(name):
    path=CASE/name;context=load(path/'input-manifest.json');execution=load(path/'execution.json')
    require(execution['returncode']==0 and execution['observations_exist'],'Native probe did not complete: '+name)
    require(execution['copy_changes']==[],'Disposable original data changed')
    for filename in ('stdout.txt','stderr.txt'):
        require(sha(path/filename)==execution[filename.split('.')[0]+'_sha256'],'Probe log fingerprint mismatch')
    commands=path/'commands.gdb'
    if not commands.exists():commands=path/'work/commands.gdb'
    require(sha(commands)==context['gdb_commands_sha256'],'Frozen debugger commands changed')
    input_file=path/'input.txt'
    if not input_file.exists():input_file=path/'work/input.txt'
    require(sha(input_file)==context['input_sha256'],'Frozen native input changed')
    if context.get('probe_input_sha256'):
        require(sha(path/'probe-input.json')==context['probe_input_sha256'],'Frozen probe metadata changed')
    if context.get('debugger_wrapper_sha256'):
        require(sha(ROOT/'tools/runtime/run_gdb.sh')==context['debugger_wrapper_sha256'],'Debugger wrapper changed')
    for filename,digest in context['isodata_sha256'].items():
        require(sha(ROOT/'vendor/isobyu'/filename)==digest,'Distribution identity mismatch')
        require(sha(path/'isodata'/filename)==digest,'Disposable data identity mismatch')
    return load(path/'observations.json'),{'directory':str(path.relative_to(ROOT)),
            'input_manifest_sha256':sha(path/'input-manifest.json'),'observations_sha256':sha(path/'observations.json'),
            'commands_sha256':sha(commands),'distribution_files':len(context['isodata_sha256'])}


def near(a,b,tolerance):
    require(math.isfinite(a) and math.isfinite(b) and abs(a-b)<=tolerance,'Numeric invariant failed')


def det3(flat):
    a,b,c,d,e,f,g,h,i=flat
    return a*(e*i-f*h)-d*(b*i-c*h)+g*(b*f-c*e)


def verify_representation(data):
    rows=data['records'];gm=[r for r in rows if r['probe']=='GM4_matrix_and_trace']
    require(len(gm)==48,'GM4 operation sample changed')
    by_op={tuple(r['inputs']['operation']):r['observed']['matrix_call']['matrix'] for r in gm}
    ops=next(r['observed']['operations'] for r in rows if r['probe']=='generate_space_group_')
    for r in gm:
        a=r['observed'];require(a['matrix_call']['error']==a['trace_call']['error']==0,'GM4 native error')
        near(sum(a['matrix_call']['matrix'][i][i] for i in range(3)),a['trace_call']['trace_output'],0.)
    products=0
    for r in rows:
        if r['probe']!='GM4_representation_product':continue
        i,j=r['inputs']['operation_indices_zero_based'];a=by_op[tuple(ops[i])];b=by_op[tuple(ops[j])]
        c=r['observed']['matrix']['matrix'];require(r['observed']['matrix']['error']==0,'Native product error')
        for row in range(3):
            for col in range(3):near(sum(a[row][k]*b[k][col] for k in range(3)),c[row][col],0.)
        products+=1
    roundtrips=[]
    for r in rows:
        if r['probe']!='GM4_orderparam_subgroup_roundtrip':continue
        a=r['observed'];require(a['lattice_column_major']==[1,0,0,0,1,0,0,0,1],'Gamma lattice changed')
        for op in a['operations']:
            matrix=by_op[tuple(op)]
            for vector in r['inputs']['columns']+a['fixed_space_basis_columns']:
                for i in range(3):near(sum(matrix[i][j]*vector[j] for j in range(3)),vector[i],0.)
        back=a['roundtrip']
        if back:
            require(back['lattice']==a['lattice_column_major'] and sorted(back['operations'])==sorted(a['operations']),'Stabilizer roundtrip failed')
        roundtrips.append({'columns':r['inputs']['columns'],'operation_count':len(a['operations']),'fixed_dimension':len(a['fixed_space_basis_columns']),'roundtrip_executed':back is not None})
    phases=[]
    for r in rows:
        if r['probe']!='GP1GQ1_translation_phase':continue
        a=r['observed'];k=r['inputs']['kparam'];t=r['inputs']['operation'];theta=2*math.pi*sum(k[i]*t[i] for i in range(3))/(k[3]*t[3])
        expected=[[math.cos(theta),math.sin(theta)],[-math.sin(theta),math.cos(theta)]]
        tolerance=32*math.ulp(1.)*(1+abs(theta))
        require(a['matrix_call']['error']==a['trace_call']['error']==0,'Phase native error')
        for i in range(2):
            for j in range(2):near(a['matrix_call']['matrix'][i][j],expected[i][j],tolerance)
        near(a['trace_call']['trace_output'],2*math.cos(theta),2*tolerance)
        phases.append({'operation':t,'comparison_tolerance':tolerance})
    gp=next(r for r in rows if r['probe']=='GP1GQ1_translation_stabilizer');lat=gp['observed']['lattice_column_major'];k=gp['inputs']['kparam']
    require(abs(det3(lat))==k[3],'Translation-kernel index mismatch')
    dots=[sum(k[r]*lat[r+3*c] for r in range(3)) for c in range(3)]
    require(all(v%k[3]==0 for v in dots) and math.gcd(*k)==1,'Translation-kernel congruence failed')
    return {'GM4_matrices':len(gm),'GM4_products':products,'roundtrips':roundtrips,'phase_comparisons':phases,
            'GP_translation_kernel':{'determinant':det3(lat),'numerator_dot_columns':dots,'index':k[3]}}


def verify_dossiers():
    context=load(CASE/'context.json')
    target=sha(ROOT/context['target']);require(target==context['target_sha256'],'REA target changed')
    require(sha(ROOT/context['runtime_manifest'])==context['runtime_manifest_sha256'],'REA runtime manifest changed')
    require(sha(CASE/'rea-plan.json')==context['plan_sha256'],'REA plan changed')
    bundle=load(CASE/'iso-dossiers.evidence-bundle.json');records={r['evidence_id']:r for r in bundle['records']};output=[]
    for p in sorted((CASE/'rea').glob('*-dossier-*.json')):
        raw=load(p);require('error' not in raw['response'],'REA RPC error');result=raw['response']['result'];require(not result.get('isError'),'REA tool error')
        e=result['structuredContent'];require(e['subject']['digest']['sha256']==target,'REA evidence target mismatch')
        require(records.get(e['evidence_id'])==e,'REA bundle/raw mismatch')
        n=e['normalized_result'];require(n['pseudocode'] and n['assembly'],'Empty dossier')
        output.append(dict(procedure=n['procedure']['name'],address=n['procedure']['address'],evidence_id=e['evidence_id'],raw=str(p.relative_to(ROOT)),raw_sha256=sha(p)))
    require(len(output)==len(records)==7,'Unexpected dossier coverage')
    for filename in ('11-export.json','12-close.json'):
        r=load(CASE/'rea'/filename)['response'];require('error' not in r and not r['result'].get('isError'),'REA lifecycle failure')
    return output


def distribution_fields(filename,names):
    raw=(ROOT/'vendor/isobyu'/filename).read_bytes();inventory=load(ROOT/'evidence/database'/(filename+'.inventory.json'))
    require(hashlib.sha256(raw).hexdigest()==inventory['sha256'],'Distribution table identity mismatch')
    fields={}
    for h in inventory['candidate_headers']:
        if h['name'] in names:
            payload=raw[h['payload_offset']:h['payload_end_exclusive']]
            require(hashlib.sha256(payload).hexdigest()==h['payload_sha256'],'Space field mismatch')
            fields[h['name']]=list(map(int,payload.split()))
    return fields


def space_fields():
    return distribution_fields('data_space.txt',('ipoint_op','lattice_ml','lattice_ml_denom','ispace_lattice','ipoint_group_order','ispace_point_group','ispace_elements','ispace_elements_pointer'))


def verify_native_operation_products(rows):
    fields=space_fields()
    groups={}
    for row in rows:
        sg=row['space_group'];ops=row['operations']
        if sg in groups:
            require(groups[sg]==ops,'Operation inputs changed inside one space group');continue
        groups[sg]=ops;lattice=fields['ispace_lattice'][sg-1]
        require(lattice==ops['lattice'],'Native lattice index mismatch')
        a,b,c=[ops[k] for k in ('a','b','ab')]
        rotations=[mat3(fields['ipoint_op'][9*(op[4]-1):9*op[4]]) for op in (a,b,c)]
        require(mul3(rotations[0],rotations[1])==rotations[2],'Native point-operation product mismatch')
        offset=(lattice-1)*36
        ml1=mat3(fields['lattice_ml'][offset:offset+9]);ml2=mat3(fields['lattice_ml'][offset+9:offset+18]);den=fields['lattice_ml_denom'][2*(lattice-1)]
        rotation=mul3(mul3(ml1,rotations[0]),ml2);ta,tb,tc=[homogeneous(op[:4]) for op in (a,b,c)]
        expected=tuple(ta[i]+sum(Fraction(rotation[i][j],den)*tb[j] for j in range(3)) for i in range(3))
        require(expected==tc,'Native affine-operation translation mismatch')
    return len(groups)


def verify_domains(observations):
    fields=space_fields();result=[]
    def rotation(op):return mat3(fields['ipoint_op'][9*(op[4]-1):9*op[4]])
    def key(m):return tuple(x for row in m for x in row)
    raw=fields['ispace_elements'];operation_records=[raw[i:i+5] for i in range(0,len(raw),5)]
    for record in observations['records']:
        inputs=record['inputs'];data=record['observed']
        _,parent=select_records(fields['ispace_point_group'],fields['ipoint_group_order'],fields['ispace_elements_pointer'],operation_records,inputs['space_group'])
        h=data['subgroup_operations'];representatives=data['orientation_representatives'];translations=data['translation_representatives']
        require(len(parent)%len(h)==0 and len(representatives)==len(parent)//len(h),'Orientation index mismatch')
        require(len(translations)==abs(det3(data['lattice_column_major'])),'Translation index mismatch')
        cosets=[{key(mul3(rotation(r),rotation(op))) for op in h} for r in representatives]
        require(all(len(c)==len(h) for c in cosets),'Duplicate point operations in a coset')
        require(sum(map(len,cosets))==len(set().union(*cosets)),'Overlapping orientation cosets')
        require(set().union(*cosets)=={key(rotation(op)) for op in parent},'Orientation cosets do not cover parent')
        states=data['domain_states'];require(len(states)==len(representatives)*len(translations),'Domain product count mismatch')
        for state in states:
            m=state['matrix'];columns=state['columns']
            require(len(columns)==len(inputs['columns']),'Domain state column mismatch')
            for source,target in zip(inputs['columns'],columns):
                for i in range(inputs['dimension']):near(math.fsum(m[i][j]*source[j] for j in range(inputs['dimension'])),target[i],1e-14)
        flattened=[[x for column in s['columns'] for x in column] for s in states]
        separation=min((max(abs(x-y) for x,y in zip(a,b)) for i,a in enumerate(flattened) for b in flattened[i+1:]),default=None)
        require(separation is None or separation>1e-6,'Domain states not distinct under native absolute threshold')
        result.append(dict(inputs=inputs,orientation_domains=len(representatives),translation_domains=len(translations),total_domains=len(states),min_state_separation=separation))
    return result


def verify_subduction(observations,metadata):
    old_map=distribution_fields('data_little.txt',('little_irr_old_map',))['little_irr_old_map']
    require(len(old_map)==4777,'Old/full IR mapping length mismatch')
    gamma={r['pointer']:r for r in metadata['records'] if r['space_group']==221 and r['label'].startswith('GM')}
    result=[]
    for case in observations['records']:
        require(case['subgroup_lattice']==[1,0,0,0,1,0,0,0,1],'This audit only covers the unit translation lattice')
        returned={r['full_pointer']:r['multiplicity'] for r in case['subduction_output']}
        require(len(returned)==len(case['subduction_output']),'Duplicate subduction output')
        for row in case['subduction_output']:
            require(1<=row['old_index']<=4777 and old_map[row['old_index']-1]==row['full_pointer'],'Subduction old/full index mismatch')
        rows=case['comparisons'];require({r['pointer'] for r in rows}==set(gamma) and len(rows)==len(gamma),'Incomplete Gamma comparison')
        worst=0.;nonzero={}
        for row in rows:
            require(all(row[k]==v for k,v in gamma[row['pointer']].items()),'Gamma record identity changed')
            d=row['dimension'];matrices=row['operation_matrices'];order=len(case['subgroup_operations'])
            require(len(matrices)==order,'Character sum missing operations')
            require(all(len(m)==d and all(len(r)==d and all(math.isfinite(v) for v in r) for r in m) for m in matrices),'Invalid subduction matrix')
            projector=[[math.fsum(m[i][j] for m in matrices)/order for j in range(d)] for i in range(d)]
            tolerance=128*math.ulp(1.)*d*max(1.,max(sum(abs(x) for x in r) for r in projector)**2)
            trace=math.fsum(projector[i][i] for i in range(d));fixed=row['fixed_space_dimension'];near(trace,fixed,tolerance)
            near(returned.get(row['pointer'],0),fixed,0.)
            if fixed:nonzero[row['pointer']]=fixed
            basis=row['fixed_space_basis_columns'];require(len(basis)==fixed and all(len(v)==d for v in basis),'Fixed-space output shape mismatch')
            for i in range(d):
                for j in range(d):
                    error=abs(math.fsum(projector[i][k]*projector[k][j] for k in range(d))-projector[i][j]);near(error,0.,tolerance);worst=max(worst,error)
            for matrix in matrices:
                for i in range(d):
                    for j in range(d):near(math.fsum(matrix[i][k]*projector[k][j] for k in range(d)),projector[i][j],tolerance)
                for vector in basis:
                    for i in range(d):near(math.fsum(matrix[i][j]*vector[j] for j in range(d)),vector[i],tolerance)
        require(returned==nonzero,'Unexpected or missing positive subduction multiplicity')
        result.append(dict(inputs=case['inputs'],subgroup_order=len(case['subgroup_operations']),Gamma_records=len(rows),positive_multiplicities=nonzero,projector_idempotence_max_residual=worst))
    return result


def verify_product_rows(metadata,observations):
    expected={r['pointer']:r for r in metadata['records']};rows=observations['records']
    require(len(rows)==len(expected) and {r['pointer'] for r in rows}==set(expected),'Product probe coverage mismatch')
    worst=0.;trace_worst=0.;min_margin=math.inf
    for r in rows:
        require(all(r[k]==v for k,v in expected[r['pointer']].items()),'Product IR metadata mismatch')
        d=r['dimension'];matrices=r['matrices'];traces=r['traces']
        require(len(matrices)==len(traces)==3 and len(r['native_errors'])==6 and all(e==0 for e in r['native_errors']),'Native product/trace error')
        require(all(len(m)==d and all(len(row)==d for row in m) for m in matrices),'Matrix shape mismatch')
        require(all(math.isfinite(v) for m in matrices for row in m for v in row) and all(math.isfinite(t) for t in traces),'Nonfinite native matrix')
        a,b,c=matrices;norms=[max(math.fsum(abs(v) for v in row) for row in m) for m in matrices]
        tolerance=128*math.ulp(1.)*d*max(1.,norms[0]*norms[1],norms[2])
        # fsum independently sums the frozen matrix products, instead of trusting
        # the debugger's reported residual or passed flag.
        error=max(abs(math.fsum(a[i][k]*b[k][j] for k in range(d))-c[i][j]) for i in range(d) for j in range(d))
        trace_error=max(abs(math.fsum(m[i][i] for i in range(d))-t) for m,t in zip(matrices,traces))
        require(error<=tolerance and trace_error<=tolerance,'Representation product or character failed at '+str(r['pointer']))
        worst=max(worst,error);trace_worst=max(trace_worst,trace_error);min_margin=min(min_margin,tolerance-max(error,trace_error))
    return dict(records=len(rows),product_max_residual=worst,trace_max_residual=trace_worst,min_tolerance_margin=min_margin,
                tolerance='128*ulp(1)*dimension*max(1, ||Da||inf*||Db||inf, ||Dab||inf); finite diagnostic, not a formal global error proof')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--report',type=Path,required=True);args=p.parse_args()
    report=args.report.resolve();require(report.is_relative_to(ROOT) and not report.is_relative_to(ROOT/'vendor'),'Report out of scope')
    dossiers=verify_dossiers();base,base_provenance=verify_run('debug-probe-v1');rep,rep_provenance=verify_run('representation-probe-v1');identity,identity_provenance=verify_run('identity-probe-v2');products,product_provenance=verify_run('product-probe-v1');domains,domain_provenance=verify_run('domain-probe-v1');subduction,subduction_provenance=verify_run('subduction-probe-v1')
    require(len(base['records'])==34,'Basic probe record count mismatch')
    result=dict(status='passed',semantic_status='partial_finite_contracts_only',dossiers=dossiers,
                provenance=[base_provenance,rep_provenance,identity_provenance,product_provenance,domain_provenance,subduction_provenance],
                representation=verify_representation(rep),identity=verify_identity(load(CASE/'identity-probe-v2/probe-input.json'),identity),
                product=verify_product_rows(load(CASE/'product-probe-v1/probe-input.json'),products),
                independently_checked_affine_products=verify_native_operation_products(products['records']),
                domains=verify_domains(domains),
                subduction=verify_subduction(subduction,load(CASE/'subduction-probe-v1/probe-input.json')),
                limitations=['Identity invariants do not prove all representation matrices/group laws','Basic comparator observations require their documented instruction-level interpretation','No CRIS production source or scientific acceptance was modified'])
    with report.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2)
    print(json.dumps({'status':result['status'],'dossiers':len(dossiers),'identity_records':result['identity']['records'],'semantic_status':result['semantic_status']}))


if __name__=='__main__':main()
