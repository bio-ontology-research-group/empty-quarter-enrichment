#!/usr/bin/env python3
import json,hashlib,sys
from pathlib import Path
p=Path(sys.argv[1]);a=Path(sys.argv[2]);old={r['path']:r for r in json.loads(a.read_text()) if r['role']=='genome'};n=p/'analysis/uniform-metabolism-v1/genomes.json';new=json.loads(n.read_text());cohort=[g for g in new if g['origin']=='enrichment'];m=[g['id'] for g in cohort if g['sha256']!=old[g['source']]['sha256']];assert not m,m
r=dict(enrichment_inputs_checked=len(cohort),exact_hash_matches=len(cohort),old_manifest_sha256=hashlib.sha256(a.read_bytes()).hexdigest(),current_manifest_sha256=hashlib.sha256(n.read_bytes()).hexdigest());(p/'provenance/enrichment-input-identity.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
