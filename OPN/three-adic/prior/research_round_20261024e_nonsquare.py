"""Independent integer Runge certificates for Phi21/Phi33 on odd A>=1000."""
from pathlib import Path
from math import isqrt
import copy
import json

ROOT=Path(__file__).resolve().parent


def add(a,b):
    out=[0]*max(len(a),len(b))
    for i,c in enumerate(a):out[i]+=c
    for i,c in enumerate(b):out[i]+=c
    while len(out)>1 and out[-1]==0:out.pop()
    return out


def mul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):out[i+j]+=c*d
    while len(out)>1 and out[-1]==0:out.pop()
    return out


def scale(a,k):return [c*k for c in a]


def shift(a,h):
    out=[0];power=[1]
    for c in a:
        out=add(out,scale(power,c));power=mul(power,[h,1])
    return out


def evaluate(a,x):
    out=0
    for c in reversed(a):out=out*x+c
    return out


def verify(data):
    assert data['scope']=='odd A>=1000,Phi21(A) and Phi33(A) nonsquare'
    assert [r['ell'] for r in data['rows']]==[7,11]
    results=[]
    for row in data['rows']:
        ell,D,F,P,T,dist=(row[k] for k in ('ell','denominator','Phi_coefficients',
                                          'sqrt_numerator','analytic_start','minimum_next_distance'))
        expected=(1024,1000,1) if ell==7 else (262144,50000,3)
        assert (D,T,dist)==expected
        degree=ell-1
        numerator=[0]*(2*ell+1)
        numerator[0]=numerator[ell]=numerator[2*ell]=1
        assert mul(F,[1,1,1])==numerator
        assert len(P)==degree+1 and P[-1]==D
        rem=add(scale(F,D*D),scale(mul(P,P),-1))
        assert rem==row['scaled_remainder'] and len(rem)<=degree
        # These three coefficientwise-positive shifts certify inequalities for
        # every real A>=7, not merely a sample of integer A values.
        upper=add([0]*(degree-1)+[D*D],scale(rem,-1))
        lower_P=add(P,[0]*(degree-1)+[D,-D])
        assert all(c>0 for c in shift(rem,7))
        assert all(c>0 for c in shift(upper,7))
        assert all(c>0 for c in shift(lower_P,7))
        residues=set()
        for a in range(1,D,2):
            r=0
            for c in reversed(P):r=(r*a+c)%D
            residues.add(r)
        assert len(residues)==row['odd_residue_count']
        assert min(D-r for r in residues)==dist
        assert D < 2*dist*(T-1)
        finite=[]
        for a in range(1001,T,2):
            n=evaluate(F,a);r=isqrt(n)
            assert r*r<n<(r+1)**2
            finite.append(a)
        assert len(finite)==row['finite_odd_values_checked']
        # Actual Phi values modulo8: needed to transfer odd v to B=1mod8.
        values=[evaluate(F,a)%8 for a in (1,3,5,7)]
        assert values==row['Phi_mod8_odd_classes']==[1,1,1,1]
        results.append({'ell':ell,'analytic_start':T,'finite_odd_values_checked':len(finite),
                        'denominator':D,'minimum_next_distance':dist})
    assert data['entire_short_classes_excluded'] is False
    return {'verified':True,'Phi21_nonsquare_for_odd_A_ge1000':True,
            'Phi33_nonsquare_for_odd_A_ge1000':True,
            'pure_high_layer_Bv_implies_v_odd_and_B_1mod8':True,
            'rows':results,'new_external_Nagell_Ljunggren_dependency':False,
            'entire_short_classes_excluded':False}


def main():
    path=ROOT/'research_round_20261024e_nonsquare.json'
    data=json.loads(path.read_text(encoding='utf8'))
    result=verify(data)
    neg=0
    for key in ('missing_row','wrong_poly','wrong_gap','false_global'):
        bad=copy.deepcopy(data)
        if key=='missing_row':bad['rows'].pop()
        elif key=='wrong_poly':bad['rows'][0]['sqrt_numerator'][0]+=1
        elif key=='wrong_gap':bad['rows'][1]['minimum_next_distance']+=1
        else:bad['entire_short_classes_excluded']=True
        try:verify(bad)
        except AssertionError:neg+=1
        else:raise AssertionError('damaged nonsquare certificate accepted')
    result['negative_checks_passed']=neg
    (ROOT/'research_round_20261024e_nonsquare_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
