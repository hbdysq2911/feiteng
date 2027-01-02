import sys,sqlite3,os,csv,zlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from server import read,ROOT,IDS
from records_r1 import branch,wall_values
def main():
    case=(sys.argv[1] if len(sys.argv)>1 else input('Case ID e.g. A1000: ')).upper()
    if case not in IDS:raise SystemExit('Unknown case')
    step=(sys.argv[2] if len(sys.argv)>2 else input('Fluent step number, or ENTER for latest checkpoint: ')).strip()
    out=ROOT/'cases'/case/'out'
    d=read(out/'resume.json');step=int(step) if step else d['step']
    with sqlite3.connect(out/'accepted.sqlite') as db:
        for rid,row in branch(db,d['head']):
            if row['step']!=step:continue
            buf=zlib.decompress(db.execute('SELECT wall FROM history WHERE id=?',(rid,)).fetchone()[0])
            table=wall_values(buf,step,row['t'])
            path=out/f'wall_{step}.csv'
            with path.open('w',encoding='utf-8-sig',newline='') as f:
                w=csv.writer(f);w.writerow('step,time_s,age_ms,epoch,zone,x_m,r_m,A_m2,Tw_K,delta_m,Qfilm_W_m2,state,film_time_s,alpha_v'.split(','))
                for record in table:w.writerow([step,row['t'],row['age_ms'],row['epoch'],*record])
            print(path);return
    raise SystemExit('Step not in the accepted recovery branch')
if __name__=='__main__':main()
