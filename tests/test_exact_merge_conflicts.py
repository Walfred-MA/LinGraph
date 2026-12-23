"""Exact merges retry candidates and re-express conflicting edits losslessly."""
from collections import defaultdict
from pathlib import Path
import dataclasses
import json
import random
import sys
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import graphvcfmerge as merge
import graphreftovcf as core


def observation(kind, pos, size, sequence='', sample=0, number=0):
    return merge.ShardedSvObservation(
        id=number, chrom='c', pos=pos, end=pos+size if kind=='DEL' else pos,
        ref='A', alt=f'<{kind}>', row_id=f'row{sample}_{number}', qual='.', filt='PASS',
        info_text='', fmt='', sample_index=sample, sample_name=f's{sample}',
        svtype=kind, size=size, sequence=sequence, qry_contig='q',
        qry_start=0, qry_end=0, qry_strand='+', cigar='', label='.', label_h='.',
        source_row_id=f'row{sample}_{number}')


def interval_case(monkeypatch, kind, blocker_kind, blocker_size=1, protected=False,
                  reverse=False):
    rng = random.Random(41)
    seq = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    reference, inserted = seq(600), seq(80)
    if kind == 'DEL':
        member = observation('DEL', 190, 200)
        representative = observation('DEL', 200, 200, sample=1)
        blocker = observation(blocker_kind, 395, blocker_size,
                              seq(blocker_size) if blocker_kind=='INS' else '', number=1)
        w0,w1 = 189,410
    else:
        member = observation('INS', 210, 80, inserted)
        representative = observation('INS', 200, 80, inserted, sample=1)
        blocker = observation(blocker_kind, 200 if blocker_kind=='INS' else 199,
                              blocker_size, seq(blocker_size) if blocker_kind=='INS' else '', number=1)
        w0,w1 = 189,220
    own = sorted([member,blocker], key=lambda o:(o.pos,o.end))
    query = merge._exact_apply(reference[w0:w1],w0,[merge._exact_edit(o) for o in own])
    qstart = 100
    shift = 0
    for o in own:
        a = qstart+o.pos-w0+shift
        b = a+len(o.sequence)
        o.qry_start, o.qry_end = (qstart+len(query)-(b-qstart),qstart+len(query)-(a-qstart)) if reverse else (a,b)
        o.qry_strand = '-' if reverse else '+'
        shift += len(o.sequence)-(o.end-o.pos)
    refs = [(0,i,o.svtype) for i,o in enumerate(own)]
    rep_ref = (1,0,kind)
    fetched = dict(zip(refs,own));fetched[rep_ref]=representative
    target_ref = next(r for r,o in zip(refs,own) if o is member)
    records = [(r,i,rep_ref if o is member else r,protected and o is blocker,o is member,2)
               for i,(r,o) in enumerate(zip(refs,own))]
    exact={'references':['ref'],'records_dir':'unused','queries':{'s0':('query',None)}}
    monkeypatch.setattr(merge,'_FAST_CONTEXT',{'shift':True,'partial_merge':False})
    monkeypatch.setattr(merge,'_fast_fetch_observations',lambda wanted:{r:fetched[r] for r in wanted})
    monkeypatch.setattr(merge,'_exact_window',lambda a,b,*args:reference[a:b])
    monkeypatch.setattr(merge,'_exact_fetch',lambda paths,chrom,a,b:reference[a:b])
    monkeypatch.setattr(merge,'_exact_placed',lambda *args:True)
    monkeypatch.setattr(merge,'_exact_window_snps',lambda *args:[])
    monkeypatch.setattr(merge,'_exact_dup_copy_spans_cached',lambda *args:{})
    forward = core.revcomp(query) if reverse else query

    class Reader:
        index={'q':(qstart+len(query),)}
        def fetch(self,contig,a,b,strand):
            assert qstart<=a<=b<=qstart+len(query)
            return forward[a-qstart:b-qstart]

    monkeypatch.setattr(merge,'_exact_reader',lambda *args:Reader())
    return ('case',0,w0,w1,records),exact,own,fetched,target_ref,reference,query


def reconstruct(result,item,own,fetched,reference,snps=(),reference_start=0):
    decisions,leftovers,drops,adds=result[1:5]
    edits=[]
    for record,o in zip(item[4],own):
        decision=decisions.get(record[0],('keep',))
        if decision[0] in ('keep','separate'):
            edits.append(merge._exact_edit(o))
        elif decision[0]=='move':
            moved,body=decision[1:3];rep=fetched[record[2]]
            edits.append((rep.pos,rep.pos+rep.size,''.join(p[1] for p in body))
                         if rep.svtype=='DEL' else merge._exact_edit(moved))
    edits.extend(merge._exact_edit(o) for o in leftovers)
    dropped={(d[1]-1,d[2].upper()) for d in drops}
    edits.extend(merge._exact_edit(s) for s in snps if (s.pos,s.sequence.upper()) not in dropped)
    edits.extend((a[1]-1,a[1],a[3]) for a in adds)
    return merge._exact_apply(reference[item[2]-reference_start:item[3]-reference_start],item[2],edits)


@pytest.mark.parametrize('reverse',[False,True])
@pytest.mark.parametrize('kind,blocker_kind,size',[
    ('DEL','DEL',1),('DEL','INS',1),('INS','INS',1),('INS','DEL',2),
    ('INS','INS',80),  # same-size conflict: this is not a small-only rule
])
def test_reexpress_conflicting_call_without_losing_sequence(monkeypatch,kind,blocker_kind,size,reverse):
    item,exact,own,fetched,target,reference,query=interval_case(
        monkeypatch,kind,blocker_kind,size,reverse=reverse)
    ordinary=merge._exact_realign_interval('c',exact,item,{},core)
    assert ordinary[1] is None or ordinary[1].get(target,('keep',))[0]!='move'
    result=merge._exact_interval_task(('c',exact,[item]))[0]
    assert result[1] is not None, result
    assert result[1][target][0]=='move'
    assert reconstruct(result,item,own,fetched,reference).upper()==query.upper()


@pytest.mark.parametrize('kind',['INS','DEL'])
def test_protected_representative_is_not_silently_displaced(monkeypatch,kind):
    item,exact,own,fetched,target,reference,query=interval_case(monkeypatch,kind,'DEL',2,protected=True)
    result=merge._exact_interval_task(('c',exact,[item]))[0]
    assert result[1] is None or result[1].get(target,('keep',))[0]!='move'


@pytest.mark.parametrize('kind',['INS','DEL'])
def test_retry_never_accepts_a_sequence_mismatch_or_mutates_input(monkeypatch,kind):
    item,exact,own,fetched,target,reference,query=interval_case(monkeypatch,kind,'DEL',2)
    before={r:dataclasses.asdict(o) for r,o in fetched.items()}
    reader=merge._exact_reader(None)
    original_fetch=reader.fetch
    def corrupted(contig,start,end,strand):
        sequence=original_fetch(contig,start,end,strand)
        return ('C' if sequence[:1]=='A' else 'A')+sequence[1:] if sequence else sequence
    reader.fetch=corrupted
    monkeypatch.setattr(merge,'_exact_reader',lambda *args:reader)
    result=merge._exact_interval_task(('c',exact,[item]))[0]
    assert result[1] is None
    assert {r:dataclasses.asdict(o) for r,o in fetched.items()}==before


@pytest.mark.parametrize('kind',['INS','DEL'])
@pytest.mark.parametrize('partial',[False,True])
def test_failed_candidate_does_not_hide_next_candidate(monkeypatch,kind,partial):
    sizes=[400,300,200] if kind=='INS' else [200,300,400]
    keys=[(kind,100,100+n if kind=='DEL' else 100,str(i)*n if kind=='INS' else '')
          for i,n in enumerate(sizes)]
    obs=[observation(kind,100,n,keys[i][3],sample=i,number=i) for i,n in enumerate(sizes)]
    rows={key:[o] for key,o in zip(keys,obs)}
    if partial: rows[keys[2]].append(dataclasses.replace(obs[2],sample_index=3,id=3))
    samples={key:{o.sample_index for o in row} for key,row in rows.items()}
    monkeypatch.setattr(merge,'_FAST_CONTEXT',dict(size_similarity=.5,sequence_similarity=.5,merge_distance=500,minsvsize=20))
    monkeypatch.setattr(merge,'_fast_pair_alignment',lambda q,t,*a,**kw:(0. if q[0]=='1' and t[0]=='0' else 1.,''))
    attempted=[]
    def realign(member,target,*args,**kwargs):
        attempted.append((member.id,target.id))
        if (member.id,target.id) in [(1,0),(2,0)]:return None,'other_variant'
        return member,('100=',[],(0,100))
    monkeypatch.setattr(merge,'_exact_realign_member',realign)
    monkeypatch.setattr(merge,'_exact_realign_deletion',realign)
    monkeypatch.setattr(merge,'_exact_realign_all',lambda members,target,fn:[fn(o,{}) for o in members])
    monkeypatch.setattr(merge,'_exact_body_score_matches',lambda *args:400)
    monkeypatch.setattr(merge,'_exact_dup_copy_spans_cached',lambda *args:{})
    monkeypatch.setattr(merge,'_exact_file_of_sample',lambda i:i)
    reasons=defaultdict(int)
    merge._exact_merge_leftover_unit(kind,list(enumerate(keys)),rows,samples,{'records_dir':'unused'},reasons,{},core)
    if kind=='INS':
        # A leftover insertion row is compared with the largest representative
        # only: what cannot move there stays on its row.
        assert [pair for pair in attempted if pair[0]==2]==[(2,0)]
        assert all(target==0 for _member,target in attempted)
        assert samples[keys[1]]=={1} and samples[keys[2]]=={2}
        if partial: assert samples[keys[0]]=={0,3}
        return
    assert (2,0) in attempted and (2,1) in attempted
    assert attempted.index((2,0))<attempted.index((2,1))
    assert samples[keys[1]]=={1,2}
    assert not rows[keys[2]]
    if partial:
        assert samples[keys[0]]=={0,3}
        assert (3,1) not in attempted


def test_failed_priority_trial_does_not_stop_next_sv(monkeypatch):
    refs=[(0,i,'DEL') for i in range(3)]
    records=[(r,i,(1,i,'DEL'),False,True,1) for i,r in enumerate(refs)]
    item=('case',0,0,1000,records)
    monkeypatch.setattr(merge,'_FAST_CONTEXT',{'shift':True})
    monkeypatch.setattr(merge,'_fast_fetch_observations',lambda wanted:{r:SimpleNamespace(size=300-r[1]*100) for r in wanted})
    partial=('case',{refs[2]:('move',)},[],[],[],{})
    monkeypatch.setattr(merge,'_exact_movement_interval',lambda *a,**kw:partial)
    attempts=[]
    def align(chrom,exact,item,cache,core,preferred=None):
        attempts.append(preferred)
        if preferred==refs[1]:return ('case',{refs[1]:('move',),refs[2]:('move',)},[],[],[],{})
        return ('case',None,'other_variant')
    monkeypatch.setattr(merge,'_exact_realign_interval',align)
    result=merge._exact_interval_task(('c',{},[item]))[0]
    assert attempts==[None,refs[0],refs[1]]
    assert set(result[1])=={refs[1],refs[2]}


def replay_d1_sample(monkeypatch,sample):
    window = Path(__file__).parent / 'data' / 'd1_exact_window.json'
    if not window.is_file():
        pytest.skip('local fixture data/d1_exact_window.json is not distributed')
    fixture = json.loads(window.read_text())
    case=next(c for c in fixture['samples'] if c['sample']==sample)
    raw=case['item']
    records=[(tuple(r[0]),r[1],tuple(r[2]),*r[3:]) for r in raw[4]]
    item=(*raw[:4],records)
    fetched={tuple(r):merge.ShardedSvObservation(**o) for r,o in case['observations']}
    own=[fetched[r[0]] for r in records]
    snps=[SimpleNamespace(**s) for s in case['snps']]
    reference,start=fixture['reference'],fixture['reference_start']
    def fetch(paths,chrom,a,b):
        assert start<=a<=b<=start+len(reference)
        return reference[a-start:b-start]
    query=case['query']
    class Reader:
        index={query['contig']:(query['start']+len(query['sequence']),)}
        def fetch(self,contig,a,b,strand):
            assert contig==query['contig']
            assert query['start']<=a<=b<=query['start']+len(query['sequence'])
            return query['sequence'][a-query['start']:b-query['start']]
    monkeypatch.setattr(merge,'_FAST_CONTEXT',{'shift':True,'partial_merge':False})
    monkeypatch.setattr(merge,'_fast_fetch_observations',lambda wanted:{r:fetched[r] for r in wanted})
    monkeypatch.setattr(merge,'_exact_fetch',fetch)
    monkeypatch.setattr(merge,'_exact_window',lambda a,b,s,c,*args:fetch(None,c,a,b))
    monkeypatch.setattr(merge,'_exact_reader',lambda *args:Reader())
    monkeypatch.setattr(merge,'_exact_placed',lambda *args:True)
    monkeypatch.setattr(merge,'_exact_dup_copy_spans_cached',lambda *args:{})
    monkeypatch.setattr(merge,'_exact_window_snps',lambda d,c,i,q,a,b:[s for s in snps if a<=s.pos<b])
    exact={'references':['ref'],'records_dir':'unused','queries':{sample:('query',None)}}
    result=merge._exact_interval_task(('NC_060946.1',exact,[item]))[0]
    target=next(r[0] for r in records if fetched[r[0]].svtype=='DEL' and fetched[r[0]].size==12159)
    assert result[1] is not None,result
    decision=result[1][target]
    assert decision[0]=='move'
    assert (decision[1].pos,decision[1].end)==(42605124,42617269)
    rebuilt=reconstruct(result,item,own,fetched,reference,snps,start)
    expected=query['sequence'] if own[0].qry_strand=='+' else core.revcomp(query['sequence'])
    assert rebuilt.upper()==expected.upper()
    return result,dict(sample=sample,D1='merged',POS=decision[1].pos,END=decision[1].end,
                       sequence_preserved=True,query_bases=len(expected),
                       leftover_SVs=len(result[2]),SNP_drops=len(result[3]),SNP_adds=len(result[4]))


@pytest.mark.parametrize('sample',['HG00621_h2','NA21309_h1','GW00019_h2','GW00033_h1'])
def test_d1_real_haplotype_calls_merge_losslessly(monkeypatch,sample):
    replay_d1_sample(monkeypatch,sample)


@pytest.mark.parametrize('other',[None,'fixed','spans'])
def test_leftover_does_not_move_across_another_call_of_its_sample(monkeypatch,other):
    """A new row's sample joins a nearby row only when it has no other call
    in the window between both rows: its assembly bases alone can hide one
    (a tandem repeat, a call already moved), and it would be on two rows
    that overlap. A call at the window's edge does not count."""
    keys=[('DEL',100,300,''),('DEL',90,300,'')]
    obs=[observation('DEL',key[1],key[2]-key[1],sample=i,number=i) for i,key in enumerate(keys)]
    rows={key:[o] for key,o in zip(keys,obs)}
    samples={key:{o.sample_index} for key,o in zip(keys,obs)}
    monkeypatch.setattr(merge,'_FAST_CONTEXT',dict(size_similarity=.5,sequence_similarity=.5,merge_distance=500,minsvsize=20))
    monkeypatch.setattr(merge,'_exact_realign_deletion',lambda member,*a,**kw:(member,([],[('DEL',90,100,'',0,0)],(0,100))))
    monkeypatch.setattr(merge,'_exact_realign_all',lambda members,target,fn:[fn(o,{}) for o in members])
    monkeypatch.setattr(merge,'_exact_flank_observation',lambda member,edit,exact:SimpleNamespace(edit=edit))
    monkeypatch.setattr(merge,'_exact_with',lambda item,**changes:item)
    monkeypatch.setattr(merge,'_exact_dup_copy_spans_cached',lambda *args:{})
    monkeypatch.setattr(merge,'_exact_file_of_sample',lambda i:i)
    claims=merge._ExactClaims({0:[(100,300)],1:[(90,300),(300,300),(60,90)]})   # edges: no conflict
    if other=='fixed': claims.fix(1,[10,95,400],[20,95,450])                 # an insertion at 95
    if other=='spans': claims.spans[1].add(80,95)                             # a deletion reaching 95
    reasons=defaultdict(int)
    merge._exact_merge_leftover_unit('DEL',list(enumerate(keys)),rows,samples,{'records_dir':'unused'},reasons,{},core,claims)
    if other is None:
        assert samples[keys[0]]=={0,1} and not rows[keys[1]]
        assert claims.log==[(1,(90,300),(100,300),((90,100),))]
        assert sorted(zip(claims.spans[1].starts,claims.spans[1].ends))==[(60,90),(90,100),(100,300),(300,300)]
    else:
        assert samples[keys[0]]=={0} and len(rows[keys[1]])==1
        assert reasons['leftover_merge_other_call']==1 and not claims.log
    # A worker's spans: each one once, whatever ranges ask for it.
    assert merge._ExactClaims(claims.subset({0:[(0,150),(120,500)]})).spans[0].starts==[100]
