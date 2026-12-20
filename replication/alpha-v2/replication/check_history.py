"""Second, independently coded audit of holdout_results.json. No data output beyond aggregates.
The extra 256-state check was added after the 16-dimensional diagnostic was run.
"""
import argparse
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
import json
from math import ceil, fsum, isclose, prod, sqrt
from pathlib import Path
from statistics import mean, pstdev, stdev
from urllib.request import urlopen
from zipfile import ZipFile
import numpy as np


def verify(json_file, archive=None):
    reference = json.loads(Path(json_file).read_text(encoding="utf-8"))
    if archive:
        blob = Path(archive).read_bytes()
    else:
        with urlopen(reference['meta']['source'], timeout=90) as response:
            blob = response.read(4_000_000)
    assert sha256(blob).hexdigest() == "d1571474ee0f6e1ff463f7fccc6c3cca74d6d18d0385b6a24c9c51498b714ea6"
    with ZipFile(BytesIO(blob)) as z:
        text = z.read('12_Industry_Portfolios_Daily.csv').decode('ascii')
    section = text.split('Average Value Weighted Returns -- Daily')[1].split('Average Equal Weighted Returns -- Daily')[0]
    header, *rows = section.strip().splitlines()
    labels = [i.strip() for i in header.split(',')]
    assert labels[1:5] == ['NoDur', 'Durbl', 'Manuf', 'Enrgy']
    data = {}
    for line in rows:
        if not line.strip():
            continue
        date, *nums = line.split(',')
        date = int(date.strip())
        if date < 19900101:
            continue
        values = [Decimal(s.strip()) for s in nums]
        assert len(values) == 12 and min(values) > Decimal('-99.99')
        assert date not in data
        signs = tuple(1 if z >= 0 else -1 for z in values[:4])
        spread = float((values[labels.index("Shops")-1]-values[labels.index("Hlth")-1])*50)
        data[date] = signs, spread
    assert list(data) == sorted(data)
    count = 0
    def close(a, b, label=""):
        nonlocal count
        assert isclose(a, b, rel_tol=2e-10, abs_tol=2e-10), (a,b,label)
        count += 1

    def make_panel(year1, year2):
        calendar = [d for d in data if year1 <= d//10000 <= year2]
        hs = Counter()
        states = Counter()
        result = []
        for prev, signal, execution, settlement in zip(calendar, calendar[1:], calendar[2:], calendar[3:]):
            assert prev < signal < execution < settlement
            s0, s1 = data[prev][0], data[signal][0]
            h = tuple(a*b for a,b in zip(s0,s1))
            hs[h] += 1
            states[s0+s1] += 1
            cheap = prod(s1)
            event = h[0] == h[2] and h[1] == h[3]
            value = 2*cheap*event
            result.append((settlement, value, cheap, data[settlement][1]))
        return result, hs, states

    display = {}
    stored = {}
    for y0, y1, which in ((1990,2009,'train'), (2010,2024,'holdout')):
        panel, hs, states = make_panel(y0, y1)
        stored[which] = panel
        n = len(panel)
        cells = sum(t != 0 for _,t,_,_ in panel)
        tab = reference[which]
        close(n, tab['n'])
        for dt, field in ((panel[0][0],'first_settlement'), (panel[-1][0],'last_settlement')):
            assert str(dt) == tab[field].replace('-','')
        close(cells/n, tab['raw_q'])
        tbar = mean(z[1] for z in panel)
        rbar = mean(z[2] for z in panel)
        close(((2*cells/n - tbar*rbar)**2)/((4*cells/n-tbar**2)*(1-rbar**2)), tab['centered_q'])
        # Walsh character matrix: H H' = 16 I. Gram eigenvalues equal 16 times pattern frequencies.
        eiglo = 16*min(hs.values())/n if len(hs) == 16 else 0.
        eighi = 16*max(hs.values())/n
        close(eiglo, tab['gram_min'])
        close(eighi, tab['gram_max'])
        close(max(1-eiglo,eighi-1), tab['gram_operator_distance'])
        if which == 'train':
            slope = 2*cells/n
            close(slope, reference['slope_through_origin'])
        close(fsum((t-slope*r)**2 for _,t,r,_ in panel)/(4*cells), tab['relative_squared_error'])
        display[which] = {'n': n, 'event_count':cells, 'raw_q':cells/n,
                          'support_of_16_ratios':len(hs), 'support_of_256_joint_signs':len(states),
                          'm_256':256*min(states.values())/n if len(states)==256 else 0,
                          'M_256':256*max(states.values())/n}
    # Direct resampling, not the production cumulative-sums implementation.
    n = len(stored['holdout'])
    event = np.asarray([t != 0 for _,t,_,_ in stored['holdout']])
    rng = np.random.default_rng(20261220)
    boot = []
    for _ in range(2000):
        start = rng.integers(0,n,size=ceil(n/21))
        sample = ((start[:,None]+np.arange(21)) % n).ravel()[:n]
        boot.append(float(event[sample].mean()))
    for x,y in zip(np.percentile(boot, [2.5,97.5]), reference['holdout_raw_q_bootstrap95']):
        close(x,y)

    def nw(x, lags):
        # Bartlett covariance as the squared norm of the full moving-sum convolution.
        centered = np.asarray(x)-mean(x)
        smooth = np.convolve(centered, np.ones(lags+1), mode='full')
        return sqrt(fsum(i*i for i in smooth)/(lags+1))/len(x)
    profits = {}
    for j, rule in ((1,'T'),(2,'R')):
        train = [z[j] for z in stored['train']]
        mu, sd = mean(train), pstdev(train)
        direction = 1 if fsum((z[j]-mu)*z[3] for z in stored['train']) >= 0 else -1
        tab = reference['rule_parameters'][rule]
        close(mu,tab['train_mean'])
        close(sd,tab['train_sd'])
        close(direction,tab['direction'])
        orders = [0]+[direction*(z[j]-mu)/sd for z in stored['holdout']]+[0]
        turns = [abs(v-u) for u,v in zip(orders,orders[1:])]
        close(fsum(turns)/n,tab['mean_turnover'])
        close(sqrt(fsum(x*x for x in orders)/n), tab['test_rms'])
        for fee in [0,1,5,10]:
            seq = [orders[i+1]*z[-1]-fee*turns[i] for i,z in enumerate(stored['holdout'])]
            seq[-1] -= fee*turns[-1]
            profits[(rule,fee)] = seq
    for name, tab in reference['settlements'].items():
        start, end = map(int,name.split('-'))
        choose = [k for k,z in enumerate(stored['holdout']) if start <= z[0]//10000 <= end]
        close(len(choose), tab['n'])
        close(mean(bool(event[k]) for k in choose), tab['raw_q'])
        for fee in (0,1,5,10):
            a = [profits['T',fee][i] for i in choose]
            b = [profits['R',fee][i] for i in choose]
            for rule, seq in (('T',a), ('R',b), ('T_minus_R',[x-y for x,y in zip(a,b)])):
                stats = tab[rule][str(fee)]
                close(mean(seq), stats['mean_bp'], 'mean')
                close(stdev(seq),stats['sd_bp'], 'sd')
                close(nw(seq,5),stats['se5'], 'nw5')
                close(nw(seq,20),stats['se20'], 'nw20')
                for sign,point in zip((-1,1),stats['ci5']):
                    close(mean(seq)+sign*1.96*stats['se5'],point)
    return {'status':'pass','scalar_checks':count,'diagnostics':display}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--results',type=Path,default=Path(__file__).with_name("holdout_results.json"))
    p.add_argument('--archive',type=Path)
    p.add_argument('--out',type=Path)
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("run without -O so assertions are active")
    ans = json.dumps(verify(args.results,args.archive), indent=2, allow_nan=False) + '\n'
    if args.out:
        args.out.write_text(ans,encoding='utf-8')
    else:
        print(ans,end='')

