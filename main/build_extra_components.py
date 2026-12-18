import csv,json,os,re
from datetime import datetime
from pathlib import Path
os.umask(0o077)
raw=Path(os.environ['HCI_RAWDATA']); keys={}; phases=['phase_1_setup','phase_2_destination','phase_3_itinerary']
with open('data/analysis_144.csv') as f:
 for r in csv.DictReader(f):keys[(r['participant'],r['scenario'])]=(int(r['block']),float(r['tct']))
assert len(keys)==144
out={}; turn_counts=[0,0,0]
for f in raw.rglob('metrics_s*.json'):
 if not re.fullmatch(r'metrics_s\d+\.json',f.name):continue
 with f.open(encoding='utf-8-sig') as h:j=json.load(h)
 k=(j['subject_id'],j['module_id'])
 if k not in keys or j['block_order']!=keys[k][0]:continue
 assert k not in out
 t=[]
 for i,ph in enumerate(phases):
  dur=[r['duration_ms'] for r in j['task_completion_times'] if r['phase']==ph];assert len(dur)==1;t.append(dur[0]/1000);turn_counts[i]+=sum(r['phase']==ph for r in j['response_latencies'])
 assert abs(sum(t)-keys[k][1])<1e-10
 rr=[r for r in j['response_latencies'] if r.get('step')=='user_retry_selection'];assert all(r['phase']==phases[1] for r in rr)
 # User-side turn: preceding agent speech offset through following agent speech onset (03 partition).
 dt=lambda s:datetime.fromisoformat(s.replace('Z','+00:00'))
 # 03 uses na.rm=TRUE separately for each observed component.
 span=sum(((r.get('url_ms') or 0)+(r.get('airl_ms') or 0))/1000 + ((dt(r['user_voice_end'])-dt(r['user_voice_start'])).total_seconds() if r.get('user_voice_end') and r.get('user_voice_start') else 0) for r in rr)
 out[k]=[*k,*t,len(rr),span]
assert set(keys)==set(out)
with open('data/review_extra_144.csv','x',newline='') as f:
 w=csv.writer(f);w.writerow(['participant','scenario','p1','p2','p3','n_retry','retry_user_s']);w.writerows(out[k] for k in sorted(out))
print('phase-turn totals',turn_counts)
