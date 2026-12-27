"""Original evaluation and verdict, called by run.py."""
from model import *
import json,csv
from pathlib import Path

def table(name,rows):
    with open(name+'.csv','x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def evaluate(top,gains):
    metrics,checks,samples,stress=[],[],[],[]
    for c in ('A','B'):
        for method in ['PI','PIDf','PULSE']:
            g=gains['PIDf' if method=='PULSE' else method]['g']
            pulse=method=='PULSE'
            for case,l,r in [('base',1.,1.)]+TEST:
                p=params(top,c,l,r)
                d,i=eq(p)
                m=margins(p,g)
                checks.append(dict(top=top,corner=c,method=method,case=case,d=d,i=i,passed=good(m),**m))
                if case=='base': continue
                for sw in (False,True):
                    tag=dict(top=top,corner=c,method=method,case=case,model='PWM' if sw else 'AVG')
                    def sample(k,u,R,d,cmd,i,v,lo,hi,span,raw):
                        if c=='A' and case=='down' and (k<=5 or k in (10,20,50,100,200,500,4000)):
                            samples.append(dict(**tag,k=k,u=u,R=R,d=d,cmd=cmd,i=i,v=v,lo=lo,hi=hi,span=span,raw=raw))
                    row=trial(top,c,l,r,g,pulse,sw,trace=sample)
                    metrics.append(dict(**tag,**row))
    for method in ['PIDf','PULSE']:
        g=gains['PIDf']['g']
        for case,l,r,opt in [('sag',.35,1.,dict(restore=100)),('delay32',1.,.7,dict(delay=32)),
                             ('vinNoise',1.,1.,dict(noise=.005)),('light100',1.,100.,{})]:
            for sw in (False,True):
                m=trial(top,'N',l,r,g,method=='PULSE',sw,**opt)
                stress.append(dict(top=top,method=method,case=case,model='PWM' if sw else 'AVG',
                                  linear_stable=stable(*loop(params(top),g,opt.get('delay',1))),**m))
    return metrics,checks,samples,stress

def verdict(top,data,checks):
    print(top)
    def get(c,case,method,model):
        return next(q for q in data if (q['corner'],q['case'],q['method'],q['model'])==(c,case,method,model))
    m=[q for q in checks if q['method']=='PULSE']
    print('  min PM/GM',min(x['pm'] for x in m),min(x['gm'] for x in m),'failures',
          [(x['corner'],x['case']) for x in m if not x['passed']])
    overall=all(x['passed'] for x in m)
    for mode in ('AVG','PWM'):
        a=[q for q in data if q['model']==mode]
        line={method:sum(x['iae'] for x in a if x['case'] in ('up','down') and x['method']==method)
              for method in ('PI','PIDf','PULSE')}
        xs=[q for q in a if q['method']=='PULSE']
        worst=max(q['peak']/get(q['corner'],q['case'],'PIDf',mode)['peak'] for q in xs if q['case'] in ('up','down'))
        load_same=all(all(q[k]==get(q['corner'],q['case'],'PIDf',mode)[k] for k in q if k!='method')
                      for q in xs if q['case'] in ('heavy','light'))
        admissible=all(q['sat']==0 and q['first_nonpos'] is None and q['tail']<=.002*NOM[top][1] for q in xs)
        baseok=all(q['first_nonpos'] is None and q['sat']==0 for q in a)
        passed=line['PULSE']<=.8*min(line['PIDf'],line['PI']) and worst<=1.1 and load_same and admissible
        print(' ',mode,line,'vs PIDf gain%',100*(1-line['PULSE']/line['PIDf']),'worst peak ratio',worst)
        print('   load_same',load_same,'admissible',admissible,'all_CCM_unsat',baseok,'mode gates',passed)
        for method in ('PI','PIDf','PULSE'):
            y=[q for q in a if q['method']==method]
            print('  ',method,'max over/under/tail/sat/jump/imax; min I',*[round(max(q[k] for q in y),7) for k in ('over','under','tail','sat','maxjump','imax')],round(min(q['imin'] for q in y),7))
        overall=overall and passed and baseok
    for method in ('PI','PIDf','PULSE'):
        y=[q for q in data if q['method']==method and q['model']=='PWM']
        print('  ',method,'max abs AVG-PWM difference peak(V),IAE(V.ms)',*[max(abs(q[k]-get(q['corner'],q['case'],method,'AVG')[k]) for q in y) for k in ('peak','iae')])
    print('  LOCK', 'MET' if overall else 'STOP')
    return overall
