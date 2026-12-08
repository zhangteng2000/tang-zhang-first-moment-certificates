from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'threshold500'))
from fractions import Fraction
from audit import I,exp,B
rows=[('.7','3.91',54),('.725','3.77',52),('.75','3.65',50),('.775','3.55',48),('.8','3.45',46),('.825','3.36',44),('.85','3.28',43),('.875','3.21',41),('.8875','3.17',40),('.9','3.14',40),('.9125','3.11',39),('.925','3.08',38),('.9375','3.05',38),('.95','3.02',37),('.9625','2.99',37),('.975','2.97',36),('.9875','2.94',36),('1','2.92',35),('1.025','2.87',34),('1.05','2.83',33),('1.1','2.74',31)]
upper=0
print("D_lower\tsigma_lower\tpanels\tintegral_upper")
for d,s,J in rows:
 label=(d,s,J)
 d,s=I(d),I(s);S=I(0)
 for j in range(J):
  l=I(j)/8;h=I(j+1)/8;k=(l+h)/2-s
  S+=exp(I('.5')-l*h/2)*((exp(k*h)*(k*h-1)-exp(k*l)*(k*l-1))/(k*k) if k>I(0) or k<I(0) else (h*h-l*l)/2)
 t=I(J)/8;z=d*t;S+=exp(-z)*(z*z+3*z+3)/(d*d)
 assert S<I('.984'),(d,s,float(S))
 print(*label,Fraction(S.hi,B),sep="\t")
 upper=max(upper,S.hi)
assert len(rows)==21 and Fraction(upper,B)<Fraction(984,1000)
