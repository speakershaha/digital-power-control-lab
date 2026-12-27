"""Compare a sustained load step with a reversal during the detector lockout."""
from pathlib import Path
import argparse,sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from run import test

def render():
    ink,muted,teal,orange='#102a43','#526980','#007568','#b44018'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="435" viewBox="0 0 960 435" role="img" aria-labelledby="title desc">',
         '<title id="title">When the load returns early</title>',
         '<desc id="desc">Simulated Boost voltage error. EVENT beats FAST on a sustained step and loses on a 100 microsecond pulse.</desc>',
         '<rect width="960" height="435" rx="12" fill="#f6f9fc"/>',
         '<g font-family="Segoe UI, Arial, sans-serif">']
    def label(x,y,s,size=14,color=ink,weight=400,anchor='start'):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{color}" font-size="{size}" font-weight="{weight}">{s}</text>')
    label(30,35,'When the load returns early',25,ink,700)
    label(30,60,'Boost simulation   /   corner B   /   100 kHz centered PWM   /   error relative to 9 V',15,muted)
    for j,(title,restore) in enumerate([('Sustained step',None),('Return after 100 µs',10)]):
        x=74+j*462
        label(x,99,title,18,ink,700)
        label(x+379,99,'12 → 8.4 Ω' if not j else '12 → 8.4 → 12 Ω',14,muted,500,'end')
        for mv in (250,125,0,-125,-250):
            y=210-.36*mv
            label(x-10,y+5,str(mv),13,muted,400,'end')
            svg.append(f'<path d="M{x} {y}h379" stroke="{muted if not mv else "#d9e3ed"}"/>')
        for i in range(5):
            label(x+379*i/4,321,f'{i/4:g}',13,muted,400,'middle')
        label(x,343,'Voltage error (mV)',13,muted)
        label(x+379,343,'Time (ms)',13,muted,400,'end')
        if j:
            svg.append(f'<path d="M{x+37.9} 120v180" stroke="#66788b" stroke-dasharray="3 4"/>')
        for h,(name,color) in enumerate([('FAST',orange),('EVENT',teal)]):
            data=[0.]
            def capture(k,u,r,d,cmd,i,v,*unused):
                if k<=100:data.append((v-9)*1000)
            row=test('B',name,'PWM','demo',1.,.7,restore=restore,trace=capture)
            assert len(data)==101 and max(map(abs,data))<250 and row['sat']==0 and row['first_nonpos'] is None
            print(title.replace('µ','u'),name,'IAE %.7f V ms | peak %.3f mV | duty TV %.5f'%(row['iae'],row['peak']*1000,row['cmd_tv']))
            xy=' '.join(f'{x+3.79*i:.2f},{210-.36*v:.2f}' for i,v in enumerate(data))
            dash='' if h else ' stroke-dasharray="6 3"'
            svg.append(f'<polyline points="{xy}" fill="none" stroke="{color}" stroke-width="2.6"{dash}/>')
            label(x+195*h,379,f'{name}   {row["iae"]:.5f}',16,color,700)
    label(30,414,'Curves show the first 1 ms. Values below each plot integrate absolute voltage error over 40 ms (V·ms). Lower is better.',14,muted)
    return '\n'.join(svg+['</g></svg>',''])

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='write a new SVG instead of comparing the committed one')
    opt=p.parse_args()
    s=render()
    if opt.out:
        with opt.out.open('x',encoding='utf8',newline='\n') as f:f.write(s)
    else:
        assert s==Path(__file__).with_name('comparison.svg').read_text(encoding='utf8')
        print('Figure reproduced')
