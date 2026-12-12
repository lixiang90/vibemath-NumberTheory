"""Exact index/11 capacity profiles for the three short W1 indices.

Nielsen size bounds and source unit constraints are proved in the note. Every
k limit below is derived from the index upper bound; no exponent is capped as
a discovery parameter. Active order-five modes are conditional on 5|n.
"""
from pathlib import Path
import copy
import json

ROOT = Path(__file__).resolve().parent


def profile(ell, R):
    nmax = 1+2*((4**R-1)//24)
    kmax = 0
    while 11**(kmax+1) <= nmax:
        kmax += 1
    rho = (2*ell) % 3
    modes = {}
    for source in ('B','T'):
        for order in (1,5):
            viable = []
            rejected = []
            for k in range(kmax+1):
                n = 11**k*(5 if order == 5 else 1)
                tau = (k+1)*(2 if order == 5 else 1)
                if source == 'B' and n % 3 != rho:
                    n *= 5
                    tau = (k+1)*(3 if order == 5 else 2)
                good = n <= nmax and tau <= R-2
                if source == 'B' and order == 5:
                    good = good and 2*k <= R-7
                rec = {'k': k, 'minimum_index': n, 'minimum_tau': tau}
                (viable if good else rejected).append(rec)
            modes[f'{source}_order{order}'] = {
                'k_upper': max(z['k'] for z in viable), 'viable': viable, 'rejected': rejected}
    return {'ell':ell,'n_A':3*ell,'a_A':3*ell-1,'omega_upper':R,
            'n_B_unit_mod3':rho,'index_upper_B_T':nmax,
            'plain_index_v11_upper':kmax,'tau_upper':R-2,'modes':modes}


def certificate():
    return {'model':'t=4,q^alpha=5,K=5,m=2,W=1',
            'occupation_three_required_for_all_short_indices':True,
            'profiles':[profile(5,24),profile(7,30),profile(11,42)],
            'A_supply':{'15':'v11(Phi5(A)) if ord11(A)=5, else 0',
                        '21':'0', '33':'1 if A=1mod11, else 0'},
            'B_active_order5_additive_unit':'v11(Phi5(B))',
            'T_active_order5_additive_unit':'v11(Phi5(T))',
            'ordinary_sources_eleven_supply':0,
            'fixed_three_source_eleven_supply':2,
            'entire_short_classes_excluded':False,'unknown_exponent_ceiling':None}


def verify(data):
    assert data['model']=='t=4,q^alpha=5,K=5,m=2,W=1'
    assert data['occupation_three_required_for_all_short_indices'] is True
    assert data['profiles']==[profile(5,24),profile(7,30),profile(11,42)]
    expected = [(12,7,12,10),(15,10,16,13),(22,17,23,19)]
    for rec,bounds in zip(data['profiles'],expected):
        R,nmax,k = rec['omega_upper'],rec['index_upper_B_T'],rec['plain_index_v11_upper']
        assert 12*(nmax-1)<4**R<=12*(nmax+1)
        assert 11**k<=nmax<11**(k+1)
        assert rec['n_B_unit_mod3']*rec['ell']%3==2
        assert tuple(rec['modes'][name]['k_upper'] for name in
                     ('B_order1','B_order5','T_order1','T_order5'))==bounds
    assert data['A_supply']=={'15':'v11(Phi5(A)) if ord11(A)=5, else 0',
                             '21':'0','33':'1 if A=1mod11, else 0'}
    assert data['B_active_order5_additive_unit']=='v11(Phi5(B))'
    assert data['T_active_order5_additive_unit']=='v11(Phi5(T))'
    assert data['ordinary_sources_eleven_supply']==0 and data['fixed_three_source_eleven_supply']==2
    assert data['entire_short_classes_excluded'] is False and data['unknown_exponent_ceiling'] is None
    return {'verified':True,'omega_upper':[24,30,42],
            'B_order1_index_v11_upper':[12,15,22],
            'B_active_order5_index_v11_upper':[7,10,17],
            'T_order1_index_v11_upper':[12,16,23],
            'T_active_order5_index_v11_upper':[10,13,19],
            'A_n21_supplies_no_eleven':True,
            'entire_short_classes_excluded':False,'unknown_exponent_ceiling':None}


def main():
    data=certificate()
    result=verify(data)
    rejected=0
    for kind in ('fake_k','fake_unit','missing_mode','global'):
        bad=copy.deepcopy(data)
        if kind=='fake_k':bad['profiles'][0]['modes']['B_order5']['k_upper']+=1
        elif kind=='fake_unit':bad['profiles'][1]['n_B_unit_mod3']=1
        elif kind=='missing_mode':bad['profiles'][2]['modes'].pop('T_order1')
        else:bad['entire_short_classes_excluded']=True
        try:verify(bad)
        except AssertionError:rejected+=1
        else:raise AssertionError('damaged profile accepted')
    result['negative_checks_passed']=rejected
    (ROOT/'research_round_20261024e_profiles.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    (ROOT/'research_round_20261024e_profiles_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
