#!/usr/bin/env python3
from pathlib import Path
import csv,json,sys,collections
p=Path(sys.argv[1]);o=p/'analysis/round4-adjudication-v1';o.mkdir(exist_ok=True)
read=lambda f:list(csv.DictReader(f.open(),delimiter='\t'))
def write(n,r):
 with (o/n).open('w') as f:w=csv.DictWriter(f,fieldnames=list(r[0]),delimiter='\t');w.writeheader();w.writerows(r)
c=read(p/'analysis/metabolism-summary-v1/candidate-differences.tsv')
dispositions={('C-27.9','M00001'):'Ambiguous PfkB-family specificity (Bakta/eggNOG conflict); no glycolysis capability contrast',('C-27.9','M00033'):'EctABC locus supported; secondary-replicon context followed up; selected references only',('C-27.9','ProP'):'Threshold-sensitive: all five references detected at 0.8',('D13_ont.15','BCCT'):'Single-family hit fails focal 1.1 threshold',('D16_ont.3','KdpABC'):'Probable frameshifted kdpA pseudogene; excluded from intact-system interpretation',('D16_ont.3','M00001'):'Different missing reference housekeeping steps; unresolved sensitivity/completeness',('D16_ont.3','M00004'):'Fails focal 1.1 threshold',('D16_ont.3','M00006'):'zwf/gnd genomic candidates; divergent MAG-only reference panel limits absence interpretation',('D16_ont.3','M00009'):'Threshold-sensitive: four references detected at 0.8',('D16_ont.3','M00579'):'Fails focal 1.1 threshold',('D25_ont.9','BCCT'):'Single transporter-family nomination; specificity unresolved',('NaB-G.1','KdpABC'):'Intact predicted local genes; divergent reference panel limits absence interpretation',('P-G.22','ProU'):'Additional ProU/OpuA-type cluster; OpuB/OpuC-type uptake also in focal and one reference'}
for r in c:r['gene_level_disposition']=dispositions[(r['focal'],r['module'])]
write('candidate-dispositions.tsv',c)
panels=read(p/'analysis/metabolism-summary-v1/reference-panels.tsv');meta={r['accession']:r for r in read(p/'analysis/reference-selection-v1/reference-metadata.tsv')};rows=[]
for r in panels:
 if r['focal'] not in ['C-27.9','P-G.22','NaB-G.1','D16_ont.3']:continue
 m=meta[r['reference']];attrs=json.loads(m['attributes_json']);evidence=' '.join(str(v) for k,v in attrs.items() if k in ['sample_type','environmental_sample','metagenome_source','isolation_source','env_package','investigation_type'])
 typ='MAG' if ('metagenom' in (evidence+' '+m['organism']).lower()) else ('isolate-supported' if attrs.get('strain') or 'culture' in m['sample_type'].lower() else 'unresolved')
 rows.append(dict(**r,reference_type=typ,type_evidence=evidence,assembly_level=m['assembly_level'],bases=m['bases'],contigs=m['contigs'],organism=m['organism']))
write('highlighted-reference-context.tsv',rows)
units={r['reference'] for r in rows if r['focal']=='P-G.22'}|{'P-G.22'};mods=read(p/'analysis/metabolism-summary-v1/module-matrix.tsv');write('aminipila-transporter-families.tsv',[r for r in mods if r['genome'] in units and r['module'] in ['ProU','OpuA','BCCT','ProP']])
# Read support summary is observational; no base-level allele reconstructed by this step.
r=read(p/'analysis/kdpa-read-support-v1/junction-pileup.tsv');summary=dict(window_bases=len(r),minimum_base_depth=min(int(x['base_depth']) for x in r),maximum_base_depth=max(int(x['base_depth']) for x in r),minimum_reference_base_fraction=min(int(x['reference_base_count'])/int(x['base_depth']) for x in r),maximum_single_indel_support=max([n for x in r for n in json.loads(x['anchored_indel_events']).values()] or [0]),interpretation='One C21 ONT alignment supports stored junction sequence; exact causal indel and HiFi-read support not determined.')
(o/'kdpa-read-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary)
