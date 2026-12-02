"""Reaggregate the archived HCC1395 predictions and audit the paper's observed outputs."""
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from contextlib import contextmanager
import csv, gzip, hashlib, itertools, json

DATA=Path(__file__).resolve().parent/'observations'
def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_json(name):
    return json.loads((DATA / name).read_text())


@contextmanager
def tsv(name):
    path = DATA / name
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8', newline='') as handle:
        yield csv.DictReader(handle, delimiter='\t')


def records(name):
    with tsv(name) as stream:
        return list(stream)


def unique(rows, key):
    values = [row[key] for row in rows]
    require(all(values) and len(values) == len(set(values)), f'Non-unique or empty {key}')
    return set(values)


def authentic_predictions(external):
    observed = {}
    for label,provider,seq,hla,metrics in [
        ('ba','mhcflurry-ba','peptide','allele',{'affinity_nM':'mhcflurry_affinity','affinity_percentile':'mhcflurry_affinity_percentile'}),
        ('el','bigmhc-el','pep','mhc',{'score':'BigMHC_EL'}),
        ('im','bigmhc-im','pep','mhc',{'score':'BigMHC_IM'}),
    ]:
        path=DATA/f'authentic/{label}-raw.csv'
        fingerprint=hashlib.sha256(path.read_bytes()).hexdigest()
        with path.open(newline='') as f:
            for i,row in enumerate(csv.DictReader(f),2):
                for metric,col in metrics.items():
                    key=(provider,metric,row[seq],row[hla])
                    require(key not in observed,'Duplicate authentic raw measurement')
                    observed[key]=(row[col],f'sha256:{fingerprint}:line:{i}:column:{col}')
    fields=('provider','metric','peptide_sequence','mhc_key')
    standard = set()
    for row in itertools.chain(*(records(f'authentic/{x}-standard.tsv') for x in ('ba','el','im'))):
        key=tuple(row[k] for k in fields)
        require(key not in standard and observed[key]==(row['score'],row['source_row']),
                'Raw/standard numeric or source mismatch')
        standard.add(key)
    require(standard==observed.keys(),'Raw and standard scopes differ')
    imported={tuple(row[k] for k in fields):row for row in external}
    require(len(imported)==len(external) and imported.keys()==observed.keys(),'Raw/observed prediction coverage differs')
    require(all(imported[key]['original_score_text']==value[0] for key,value in observed.items()),
            'Saved imported original score string changed')
    return dict(measurements=len(observed), raw_standard_and_import_match=True)


def snapshot(selected, pilot_queries):
    candidates,origins,preds=(records(f'hcc1395/{name}.tsv') for name in ('pmhc_candidates','origins','pmhc_predictions'))
    edges=records('hcc1395/candidate_origin_links.tsv')
    causal=records('hcc1395/origin_event_links.tsv')
    events=records('hcc1395/events.tsv')
    candidate_ids = unique(candidates, 'candidate_id')
    origin_ids = unique(origins, 'origin_id')
    event_ids = unique(events, 'event_id')
    saved_source = records('pilot/source-vcf-rows.tsv')
    allele_columns = ('contig', 'pos', 'ref', 'alt')
    event_keys = {tuple(row[key] for key in allele_columns) for row in events}
    require(len(saved_source) == len(events) == len(event_keys)
            and event_keys == {tuple(row[key] for key in allele_columns) for row in saved_source},
            'Pilot source VCF allele identity differs')
    pmhc_queries = {(row['peptide_sequence'], row['mhc_key']) for row in candidates}
    require(len(pmhc_queries) == len(candidates)
            and pmhc_queries == {pair for pair in pilot_queries if pair[0] in selected},
            'Snapshot peptide-HLA membership differs from full pilot')
    require(len(edges) == len({(r['candidate_id'], r['origin_id']) for r in edges})
            and all(r['candidate_id'] in candidate_ids and r['origin_id'] in origin_ids for r in edges)
            and all(r['origin_id'] in origin_ids and r['event_id'] in event_ids for r in causal),
            'Snapshot linkage differs')
    scopes=Counter((r['record_kind'],r['provider'],r['metric']) for r in preds)
    external=[r for r in preds if r['record_kind']=='measurement' and r['source']=='External']
    trace=authentic_predictions(external)
    require(len(causal)==len({(r['origin_id'],r['event_id'],r['link_role']) for r in causal}),
            'Repeated source relation')
    kinds={'BA':('mhcflurry-ba','affinity_nM'),'EL':('bigmhc-el','score'),'IM':('bigmhc-im','score')}
    rank={}
    evaluated={}
    for label,(provider,metric) in kinds.items():
        found=[r for r in external if r['provider']==provider and r['metric']==metric and r['prediction_status']=='evaluated']
        require(bool(found),f'Missing {label} evaluated records')
        evaluated[label]={r['candidate_id'] for r in found}
        directions={r['score_direction'] for r in found}
        require(directions in ({'lower_is_better'}, {'higher_is_better'}) and
                len({(r['predictor_version'], r['run_id'], r['task']) for r in found}) == 1,
                f'Invalid {label} score scope')
        require(len(found) == len(evaluated[label]) and evaluated[label] == candidate_ids,
                f'Invalid {label} candidate coverage')
        direction=1 if directions=={'lower_is_better'} else -1
        proxy={}
        for r in sorted(found,key=lambda x:(direction*Decimal(x['raw_score']),x['mhc_key'],x['candidate_id'])):
            proxy.setdefault(r['peptide_sequence'],r)
        rank[label]=[r['peptide_sequence'] for r in sorted(proxy.values(),
             key=lambda x:(direction*Decimal(x['raw_score']),x['peptide_sequence'],x['mhc_key']))]
    overlap={}
    for n in (5,10):
        pairs={}
        for a,b in itertools.combinations(rank,2):
            x,y=set(rank[a][:n]),set(rank[b][:n])
            pairs[f'{a}/{b}']={'intersection':len(x&y),'Jaccard':len(x&y)/len(x|y)}
        overlap[n]=pairs
    seq_origins=defaultdict(set)
    for r in origins:
        seq_origins[r['peptide_sequence']].add(r['origin_id'])
    agrn='AAPCRVLPQG'
    oids=seq_origins[agrn]
    cids={r['candidate_id'] for r in candidates if r['peptide_sequence']==agrn}
    def events_for(ids):
        return {r['event_id'] for r in causal if r['origin_id'] in ids and r['link_role']=='generation_source_set_member'}
    return dict(sequences=len(seq_origins),Origins=len(origins),pMHC=len(candidates),links=len(edges),
                external=len(external),source_vcf_alleles_linked=len(event_keys),authentic_trace=trace,common_evaluated=len(set.intersection(*evaluated.values())),measurements=[[*k,v] for k,v in scopes.items()],event_records=len(events),
                linked_events=len(events_for({r['origin_id'] for r in origins})),
                origin_histogram=Counter(len(v) for v in seq_origins.values()),
                lexical_membership_matches=(selected==set(seq_origins)),overlap=overlap,
                sequences_by_gene={g:len({r['peptide_sequence'] for r in origins if r['gene_symbol']==g})
                                   for g in sorted({r['gene_symbol'] for r in origins})},
                phase=Counter(r['phase_status'] for r in origins),
                missing_Origin_gene_tpm=sum(r['gene_tpm']=='' for r in origins),
                missing_Origin_transcript_tpm=sum(r['transcript_tpm']=='' for r in origins),
                self_lookup_status=Counter(r['self_match_status'] for r in candidates),
                self_exact_match=Counter(r['self_exact_match'] for r in candidates),
                technical_eligibility=Counter(r['technical_eligibility'] for r in candidates),
                default_include=Counter(r['default_include'] for r in candidates),
                AGRN=dict(origins=len(oids),pMHC=len(cids),
                    links=sum(r['candidate_id'] in cids and r['origin_id'] in oids for r in edges),
                    measurements=sum(r['candidate_id'] in cids for r in external),events=len(events_for(oids)),
                    transcript_versions=sorted(r['transcript_id']+'.'+r['transcript_version']
                                               for r in origins if r['origin_id'] in oids)))



def main():
    pool=records('pilot/origins.tsv.gz')
    pool_i=sorted({r['peptide_sequence'] for r in pool if 8<=len(r['peptide_sequence'])<=12})
    require(len(pool_i)==290,'Unexpected length-8–12 pool size')
    selected={p for n in range(8,13) for p in [x for x in pool_i if len(x)==n][:3]}
    pilot_queries={(r['peptide_sequence'],r['mhc_key']) for r in records('pilot/candidates.tsv.gz')}
    hcc=snapshot(selected,pilot_queries)
    require(hcc['lexical_membership_matches'],'Unexpected selected sequences')
    require((hcc['sequences'],hcc['pMHC'],hcc['Origins'],hcc['links'],hcc['external'])==(15,75,36,180,300),'HCC1395 counts differ')
    cases=records('phase/Phase_Case_Summary.tsv')
    pairs=records('phase/Table_S1_Phase_Candidates.tsv')
    origins=records('phase/Table_S2_Phase_Origins.tsv')
    key=lambda r:(r['case_id'],r['candidate_id'])
    linked=set(map(key,pairs))
    require(len(pairs)==len(linked)==16 and len(origins)==36 and {key(r) for r in origins}==linked,'Phase links differ')
    for case in cases:
        rows=[r for r in pairs if r['case_id']==case['case_id']]
        require(len(rows)==int(case['target_pairs']) and sum(r['selected']=='True' for r in rows)==int(case['selected']),'Phase counts differ')
    checks=records('molecular/Checks.tsv')
    require(len(checks)==2500 and all(r['PASS']=='True' for r in checks),'Molecular check result differs')
    molecular=records('molecular/Table_S3_Reconstruction.tsv')
    counts=Counter(r['case_id'] for r in checks)
    require(len(molecular)==11 and unique(molecular,'case_id')==set(counts),'Reconstruction case IDs differ')
    require(all(int(r['verification_checks_passed'])==counts[r['case_id']] for r in molecular),'Reconstruction check totals differ')
    require({r['case_id'] for r in molecular if r['separate_R_reader']=='PASS'}=={'M01','M02','M03','M04'},'Separate Reader cases differ')
    require({r['core_revision'] for r in molecular}=={'2e2016a7d60d504200a50598e012b091ee4c4821'},'Reconstruction source revision differs')
    print(json.dumps(dict(hcc1395=hcc,phase=cases,molecular_conditions=molecular,molecular_checks=len(checks)),indent=2,sort_keys=True))


if __name__=='__main__': main()
