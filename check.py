"""Reproduce the main tables. With --full also compare all theta coefficients.
The default is a short cross-section. --inverse runs every inverse problem.
"""
import argparse
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import census
import compact
import inputs
import rays
import shape
import theta
import window
from lattice import require


def quick(data):
    census.long_matrices(data)
    require(census.one(0,data)['entries']==89)
    print('Register      5,189 matrices, 1,879 pairs and 477 triples',flush=True)
    difficult = census.one(4482,data)['cutoffs']
    require(difficult==dict(ternary={8:24250,20:24334,24:24334,32:24354},
                            finite=24345,two=24371,finite_with_volume=24255,
                            two_with_volume=24345))
    print('Group 4482    finite 24345, exact 24371, with volume 24255 and 24345',flush=True)
    cases = theta.run(data,[0,422])
    require([(r['level'],r['bound'],r['pairs']) for r in cases]==[(124,32,80),(682,192,536)])
    print('Two examples  all coefficients agree through the bounds 32 and 192',flush=True)
    win = window.verify()['window']
    require([win[k] for k in ('plane','intermediate','final')]==[6,26,6])
    rays.verify()
    print('Reciprocity   four endpoint tests, exceptional depths 37 and 59',flush=True)
    r = shape.verify()
    require(r['by_vertices']==[(0,29329),(1,289),(2,27),(4,1)] and len(r['overlap'])==21)
    print('Unknown unit  244 segments, 29646 intersections tested',flush=True)


def inverse(data):
    stats = census.summary(data)
    require(stats['distinguish']==[
        [1,381,1],[3,1312,1037],[7,2004,1925],[15,2225,2213],
        [31,2286,2280],[63,2329,2326],[127,2345,2344],[255,2352,2352],
        [511,2355,2355],[911,2355,2355],[913,2356,2356]])
    require(stats['levels']==[[2355,2355,2355],[5485,5485,5213],
            [20284,20284,10713],[117760,117760,8527]])
    require(stats['attempts']=={1:897,2:1453,3:4,4:1})
    require(stats['first_shell']=={1:2211,2:92,3:50,4:2})
    print('All inverses  913 identifies the list, 8229 suffices outside 4482',flush=True)
    for side,counts in [('P',(690,1969,0,0)),('D',(1011,2776,224,317))]:
        r = compact.verify(side)
        a,b = r['intervals'],r['scalars']
        require((a['visited'][-1],b['visited'][-1],a['mixed'],b['mixed'])==counts)
        print('Middle',side,'    '+str(r['cells']),'intervals and',r['points'],'single values',flush=True)


def all_coefficients(data):
    rows = theta.run(data,sorted(data))
    out = theta.summarize(rows)
    require(out['digest']=='be06d3f5224983ae379bd68335a206b00e2da71afe6c790fc92917ddde4d91f9')
    require(out['levels']==977 and out['largest_bound']==(1119744,2310))
    require(max(r['level'] for r in rows)==2825604 and sum(r['scale']==2 for r in rows)==115)
    require(sum(len(data[r['key']][0])*(r['bound']+1) for r in rows)==633345443)
    require(sum(len(data[r['key']][0])*r['pairs'] for r in rows)==3641912343)
    print('Theta series  all 2356 components agree through their bounds',flush=True)


if __name__=='__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument('--inverse',action='store_true',help='all inverse checks')
    mode.add_argument('--full',action='store_true',help='all inverse and coefficient checks')
    opt = ap.parse_args()
    registry = inputs.load()
    quick(registry)
    if opt.inverse or opt.full:
        inverse(registry)
    if opt.full:
        all_coefficients(registry)
    print('PASS')
