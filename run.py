"""Single-process reproduction. No packages or network required."""
import argparse, csv, json, math, os, random, sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import model as m
import bench, check
from event import Event

TOP='Boost'
GAINS=json.loads((HERE/'Boost.json').read_text())
METHODS=('PI','PIDf','PULSE','FAST','EVENT')
MODES=('AVG','PWM')
TESTS=[('base',1.,1.)]+m.TEST

def save(out,name,rows):
    with (out/name).open('x',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def config(method):
    m.ALPHA=.35 if method in ('FAST','EVENT') else .65
    return GAINS['PI' if method=='PI' else 'PIDf']['g']

def test(c,method,mode,case,l,r,trace=None,**opts):
    g=config(method)
    extra=Event() if method=='EVENT' else None
    log=[]
    sw=mode=='PWM'
    delay=opts.get('delay',1)
    row=m.trial(TOP,c,l,r,g,method in ('PULSE','FAST'),sw,extra=extra,record=log,trace=trace,**opts)
    initial=m.eq(m.params(TOP,c))[0]
    cmds=[initial]*delay+[a for _,a,_ in log]
    assert all(d==cmds[i] for i,(_,_,d) in enumerate(log))
    costs={}
    for j,k in [(1,'cmd'),(2,'applied')]:
        diffs=[abs(entry[j]-(log[t-1][j] if t else initial)) for t,entry in enumerate(log) if entry[0]>=0]
        assert len(diffs)==4000
        costs[k+'_max']=max(diffs)
        costs[k+'_tv']=math.fsum(diffs)
    assert costs['cmd_max']==row['maxjump'] and abs(costs['cmd_tv']-row['tv'])<1e-8
    return dict(corner=c,method=method,case=case,model=mode,events=','.join(extra.events[:4]) if extra else '',
                count=len(extra.events) if extra else 0,**row,**costs)

def margins(c,method,case,l,r):
    g=config(method)
    p=m.params(TOP,c,l,r)
    a=m.margins(p,g)
    pwm_pm=pwm_gm=''
    if method=='EVENT':
        # Independent RK4 Jacobian and phasor calculation on both plants.
        df,dm,_,_=check.gaincheck(p,g)
        assert df<.01 and dm<.001
        d,_=m.eq(p)
        lo,hi=d-.01,d+.01
        for _ in range(40):
            d=(lo+hi)/2
            i,v=m.periodic(p,d)
            if v>p[2]:hi=d
            else:lo=d
        assert abs(v-p[2])<1e-9
        pwm_pm,pwm_gm=check.gaincheck(p,g,(d,i,v))
    return dict(corner=c,method=method,case=case,pwm_pm=pwm_pm,pwm_gm=pwm_gm,**a)

def judge(group,corners,mode,data,ms):
    rows=[x for x in data if x['corner'] in corners and x['model']==mode]
    idx={(x['method'],x['corner'],x['case']):x for x in rows}
    assert len(idx)==len(rows)==len(METHODS)*4*len(corners)
    def pairs(line):
        return [(c,t) for c in corners for t,_,_ in m.TEST if (t in ('up','down'))==line]
    def sums(line):
        return {method:sum(idx[method,c,t]['iae'] for c,t in pairs(line)) for method in METHODS}
    def worst(base,key,line):
        return max(idx['EVENT',c,t][key]/idx[base,c,t][key] for c,t in pairs(line))
    u,v=sums(True),sums(False)
    z=[q for q in ms if q['corner'] in corners and q['method']=='EVENT']
    assert len(z)==5*len(corners)
    peak=worst('PIDf','peak',True)
    gates=dict(line=u['EVENT']<=.8*min(u['PIDf'],u['PI']),peak=peak<=1.10,
        load=all(worst(base,k,False)<=1 for base in ('PIDf','FAST') for k in ('iae','peak')),
        combined=all(u['EVENT']+v['EVENT']<u[b]+v[b] for b in ('PULSE','FAST')),
        range=all(x['sat']==0 and x['first_nonpos'] is None for x in rows),
        tail=all(x['tail']<=.018 for x in rows if x['method']=='EVENT'),
        margins=all(m.good(q) and q['pwm_pm']>=45 and q['pwm_gm']>=6 for q in z))
    print(group,mode,'line IAE',*[f"{k}={u[k]:.7f}" for k in METHODS])
    print(' load IAE',*[f"{k}={v[k]:.7f}" for k in METHODS])
    print(' line peak/PIDf %.4f, worst load IAE/peak vs PIDf %.4f/%.4f vs FAST %.4f/%.4f'%(
        peak,*(worst(b,k,False) for b in ('PIDf','FAST') for k in ('iae','peak'))))
    print(' min PM/GM AVG & PWM',*(round(min(q[k] for q in z),5) for k in ('pm','gm','pwm_pm','pwm_gm')),gates)
    return all(gates.values())

def run(out,full):
    out.mkdir()
    m.ALPHA=.65
    if full:
        assert json.loads(json.dumps(dict(m.tune(TOP))))==GAINS
        print('Reproduced frozen PI/PIDf grid')
    hist,old,_,_=bench.evaluate(TOP,GAINS)
    assert not bench.verdict(TOP,hist,old)
    assert abs(min(x['pm'] for x in old if x['method']=='PULSE')-41.844363)<1e-5
    rng=random.Random(822712)
    groups={'known':['A','B'],'new':['H'+str(j) for j in range(4)]}
    for c in groups['new']:m.VAR[c]=(rng.uniform(.85,1.15),rng.uniform(.8,1.2),rng.uniform(.75,1.25))
    save(out,'corners.csv',[dict(corner=k,L=a,C=b,r=d) for k,(a,b,d) in m.VAR.items()])
    data=[];ms=[];stress=[]
    for c in groups['known']+groups['new']:
        for method in METHODS:
            for case,l,r in TESTS:
                ms.append(margins(c,method,case,l,r))
                if case=='base':continue
                for mode in MODES:
                    row=test(c,method,mode,case,l,r)
                    if method in METHODS[:3] and c in groups['known']:
                        oldrow=next(x for x in hist if all(x[k]==row[k] for k in ('corner','method','case','model')))
                        assert all(k=='top' or row[k]==v for k,v in oldrow.items())
                    data.append(row)
    for method in METHODS[1:]:
        for mode in MODES:
            for width in (10,40,100):
                stress.append(test('B',method,mode,'return'+str(width),1.,.7,restore=width))
            for case,l,r,opts in [('sag',.35,1.,dict(restore=100)),('delay32',1.,.7,dict(delay=32)),
                                    ('vinNoise',1.,1.,dict(noise=.005)),('light100',1.,100.,{}),
                                    ('aboveTrigger',1.,1.,dict(noise=.007))]:
                stress.append(test('N',method,mode,case,l,r,**opts))
    for name,rows in [('metrics.csv',data),('margins.csv',ms),('stress.csv',stress)]:save(out,name,rows)
    results=[judge(group,corners,mode,data,ms) for group,corners in groups.items() for mode in MODES]
    for x in stress:
        if x['model']=='PWM' and x['method']=='EVENT':
            print(x['case'],'events',x['count'],'first_nonpos',x['first_nonpos'],'sat',x['sat'],'TV %.6g'%x['cmd_tv'])
    reversal={x['method']:x for x in stress if x['case']=='return10' and x['model']=='PWM'}
    assert reversal['EVENT']['count']==1
    assert reversal['EVENT']['iae']>2*reversal['FAST']['iae']
    print('100 us reversal: EVENT / FAST IAE',reversal['EVENT']['iae'],reversal['FAST']['iae'])
    print('EVENT', 'MET' if all(results) else 'STOP')
    return all(results)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('new_dir',type=Path)
    p.add_argument('--full',action='store_true')
    args=p.parse_args()
    if os.name=='nt':
        import ctypes
        k=ctypes.windll.kernel32
        a,b=ctypes.c_size_t(),ctypes.c_size_t()
        h=ctypes.c_void_p(-1)
        assert k.GetProcessAffinityMask(h,ctypes.byref(a),ctypes.byref(b))
        assert k.SetProcessAffinityMask(h,ctypes.c_size_t(a.value & -a.value))
    sys.exit(0 if run(args.new_dir,args.full) else 1)
