"""Verify the six negative-m rows at the end of Appendix B using exact fractions."""
import csv
from fractions import Fraction as F
from pathlib import Path


def exp_negative(x):
    """Enclose exp(-x) by consecutive alternating Taylor sums, then square."""
    if x < 0:
        raise ValueError('A nonnegative argument is required')
    squares = 0
    while x > 1:
        x /= 2
        squares += 1
    term = total = F(1)
    for j in range(1, 21):
        term *= -x / j
        total += term
    low, high = total - term*x/21, total
    for _ in range(squares):
        low, high = low*low, high*high
    return low, high


def check_row(row):
    y0, y1 = row['y_lo'], row['y_hi']
    v, d, s, r = (row[k] for k in ('v', 'd', 's0', 'R'))
    cap, early_cap = row['K'], row['K0']
    intercept = F('.989')*F('.227') - F('.073')
    assert d <= intercept + (F('.635') - row['k'])*y0
    assert s <= row['k']*row['L']/F('1.1') and v <= 8*row['L']/9
    tail_ratio = F('.177')/F('.635') if y1 is None else F('.177')*y1/(intercept+F('.635')*y1)
    assert r >= tail_ratio
    q2, q3 = F('1.322'), F('2.607')
    if y1 is not None:
        excess = (1 + F('2.5')*(y1+F('.5')))/81
        q2, q3 = min(q2, 1+excess), min(q3, 1+5*excess)
    assert q2 + q3/7 <= cap and F('.694')*q2 + q3/14 <= early_cap
    # The two rational maxima follow by differentiation on either side of v.
    slope = early_cap/d
    assert 0 < s <= v and slope > 2*r*r*v
    def early(a):
        return (slope*(a-s) + r*r*a*a)/min(a,(a+v)/2)**2
    bounds = [max(early(min(v, 2*s)), early(max(v, slope*(v+2*s)/(slope-2*r*r*v))))]
    e1, e2 = exp_negative(F(1))[1], exp_negative(F(2))[1]
    bounded = tail = F(0)
    for b,c in [(F('.5'), F('.7')), (F('.7'), F('.9'))]:
        decay = s + (v-s)*b
        bounded += cap*e1*(exp_negative(decay*b)[1]-exp_negative(decay*c)[0])/(d*(1-c)*decay)
        tail += (4*r*r*e2*exp_negative(v*b*b)[1]*(1-exp_negative(2*v*b*(c-b))[0])
                 /(min(b*(1-b)**2, c*(1-c)**2)*2*v*b))
    last = (cap/(F('.9')*d) + F('.004')*e2/F('.162')**2)*exp_negative(F('.81')*v)[1]
    # log 2 = 2 atanh(1/3); bound the positive tail by a geometric series.
    u = F(1,3)
    log2_high = 2*sum(u**(2*j+1)/(2*j+1) for j in range(12))+2*u**25/(25*(1-u*u))
    endpoint = F('.1') + F('.01')*q2*log2_high/s + exp_negative(v)[1]
    bounds.extend([bounded, tail, last, endpoint])
    ceilings = [row[k] for k in ('early', 'middle_B', 'middle_H', 'last', 'endpoint')]
    assert all(value <= limit for value,limit in zip(bounds,ceilings))
    assert sum(ceilings) < 1
    return sum(ceilings)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    with Path(__file__).with_name('origin-negative.tsv').open(encoding='ascii') as stream:
        rows = [{k: None if v=='inf' else F(v) for k,v in row.items()}
                for row in csv.DictReader(stream, delimiter='\t')]
    assert len(rows)==6 and rows[0]['y_lo']==0 and rows[-1]['y_hi'] is None
    assert all(a['y_hi']==b['y_lo'] for a,b in zip(rows,rows[1:]))
    totals = [check_row(row) for row in rows]
    print('30 scalar upper bounds verified; largest sum of printed ceilings:', max(totals))
