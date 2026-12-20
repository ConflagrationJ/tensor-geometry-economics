"""Draw Figure 1 locally. Uses the paper's thresholds and simulated-data-free quote table."""
import argparse
import csv
from pathlib import Path
from html import escape

teal,navy,brown,grey,grid,light,white='#076965','#132D3B','#95532D','#526A74','#C4D5D5','#EDF4F3','#FFFFFF'
svg=[]
def line(x,y,x2,y2,c=grid,w=1.4,dash=None):
    p=' stroke-dasharray="'+dash+'"' if dash else ''
    svg.append(f'<path d="M{x:.3f} {y:.3f}L{x2:.3f} {y2:.3f}" fill="none" stroke="{c}" stroke-width="{w}"{p}/>')
def text(x,y,string,c=navy,sz=16,anchor='start',bold=False,font='Microsoft YaHei'):
    svg.append(f'<text x="{x:.3f}" y="{y:.3f}" font-family="{font}" font-size="{sz}" font-weight="{700 if bold else 400}" fill="{c}" text-anchor="{anchor}">{escape(string)}</text>')
def point(x,y,c=teal,r=4.,ring=False):
    svg.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}" fill="{white if ring else c}" stroke="{c}" stroke-width="2.2"/>')

def numeric(x,y,s,c=grey,align='end',bold=False):
    text(x,y,s,c,18,align,bold,'Cambria')

def plot(path,out):
    svg.clear()
    svg.append('<svg xmlns="http://www.w3.org/2000/svg" width="920" height="344" viewBox="0 0 920 344" role="img" aria-labelledby="title">')
    svg.append('<title id="title">左图为固定冲击斜率下的净额跳跃，右图为线性最小平方报价下的价格解释比例与冲击斜率。</title>')
    with path.open(encoding='utf8') as f:rows=list(csv.DictReader(f))
    assert len(rows)==101
    coords=[(float(r['prob']),float(r['impact']),float(r['explained'])) for r in rows]
    assert all(left[2]<right[2] for left,right in zip(coords,coords[1:]))
    assert 0<max(range(101),key=lambda j:coords[j][1])<100
    text(4,25,'A　固定斜率下，在场者的单期净额',teal,18,bold=True)
    text(480,25,'B　按订单流定价，信息含量与冲击斜率',teal,18,bold=True)
    line(456,8,456,334,grid,1.1)
    for ix,(start,end,cap) in enumerate([(48,425,.6),(528,898,.8)]):
        y=lambda v:273-192*v/cap
        for i in range(4+ix):
            yy=y(.2*i)
            numeric(start-9,yy+6,f'{.2*i:.1f}')
            line(start,yy,end,yy,grid,1.2)
        if ix==0:
            x=lambda u:start+(end-start)*(.8-u)/.60
            gross=lambda n:25/(3+2*n)**2
            theta=lambda n:15/((2*n+1)*(2*n+3))
            text(48,56,'按势函数选择，虚线处新增一家',grey,15.5)
            for fee in [.8,.6,.4,.2]:
                numeric(x(fee),298,f'{fee:.2f}',grey,'middle')
            text((start+end)/2,329,'全行业每期费用从高到低',grey,16,'middle')
            for n in [1,2,3]:
                a,b=min(.8,theta(n)),max(.20,theta(n+1))
                line(x(a),y(gross(n)-a),x(b),y(gross(n)-b),teal,3.65)
                if n<3:
                    line(x(b),y(gross(n)-b),x(b),y(gross(n+1)-b),brown,2,'5 6')
                    point(x(b),y(gross(n)-b),teal,4.3,True)
                    point(x(b),y(gross(n+1)-b),teal,4.3)
            for fee,n,offset in [(.60,1,105),(.33,2,191)]:
                xx,yy=x(fee),y(gross(n)-fee)
                point(xx,yy,navy,5.6)
                numeric(xx-9,yy-13,f'{gross(n)-fee:.3f}',navy,'end',True)
            text(82,229,'一家',grey,16)
            text(337,175,'两家',grey,16,'middle')
        else:
            x=lambda v:start+(end-start)*v
            for p in [0,.25,.5,.75,1]:
                numeric(x(p),298,f'{100*p:.0f}%',grey,'middle')
            text((start+end)/2,329,'每家独立进入的概率',grey,16,'middle')
            for xx,label,col,dash in [(532,'价格解释比例',teal,None),(724,'冲击斜率 / 风险系数',brown,'9 5')]:
                line(xx,50,xx+28,50,col,3.,dash)
                text(xx+36,56,label,grey,15.5)
            for j,c,dash in [(1,brown,'stroke-dasharray="8 5"'),(2,teal,'')]:
                points=' '.join(f'{x(p[0]):.3f},{y(p[j]):.3f}' for p in coords)
                svg.append(f'<polyline points="{points}" fill="none" stroke="{c}" stroke-width="3.4" {dash}/>')
                point(x(1),y(coords[-1][j]),c,3.6)
    svg.append('</svg>')
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text('\n'.join(svg)+'\n',encoding='utf8')

if __name__=='__main__':
    here=Path(__file__).resolve().parent
    a=argparse.ArgumentParser()
    a.add_argument('--input',type=Path,default=here/'results'/'endogenous_symmetric.csv')
    a.add_argument('--out',type=Path,default=here/'entry.svg')
    cmd=a.parse_args()
    plot(cmd.input,cmd.out)
