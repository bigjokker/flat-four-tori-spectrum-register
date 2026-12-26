"""Read the ten original data files, using zero-based IDs throughout."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import json
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lattice import check, require, scaled

ROOT = Path(__file__).resolve().parent
FILES = """8e0b2361c04b21dc02be2ec2ef45e44792dda02980e9ba96676e201c59876778  data/register_deltas/01_r161_base.json
14cd1892f1dac6640a31311c97e373fa1d516a557f1db8b87f9f595ae13c2adf  data/register_deltas/02_r161_centres.json
d6f341eae7cd0b4c7d67bd479f9fa3e7d533e26c63b81117d0eda29f7a3a17d8  data/register_deltas/03_r162_final.json
02b52e410cf35516ab09ea043186ea59543cde702a19046fdc6bf6c2fb781049  data/register_deltas/04_r163.json
b8d949304b0a737522af5198b2098356edd69a516ec7e4d660e54269300e085f  data/register_deltas/05_r164.json
a1afd1c91e6d5bbfc70f31d5880488c802dfe18e032e99ebe099493200e2b448  data/register_deltas/06_r165.json
add26e065e05438acee96ba94f0f0c1b6d57c5d68c8223672ccf5ca2da5a72cd  data/register_deltas/07_r166.json
9d9d630af4180c1ae3c2f6c99db6eca8cf7cc938dcaa0e0c35329ea5f3d37f70  data/register_deltas/08_r168.json
1a446800761c91dfefc3c5ba8205e12f87ba655a019bf1157f213d47e1c53be6  data/register_deltas/09_r173.json
2b8cec7974b0e07d6e148039df6c74bcdaecc6fcc3ed7ffb7b2cfeced7a882ad  data/register_deltas/10_r174.json"""


def load():
    grams = []
    adj = defaultdict(set)
    for i, line in enumerate(FILES.splitlines(), 1):
        pin, name = line.split()
        raw = (ROOT / name).read_bytes()
        require(sha256(raw).hexdigest() == pin, name)
        row = json.loads(raw)
        require(row["step"] == i and row["first_id"] == len(grams))
        for g in row["grams"]:
            matrix = tuple(tuple(x) for x in g)
            check(scaled(matrix,2))
            grams.append(matrix)
        for a, b, _ in row["edges"]:
            require(0 <= a < len(grams) and 0 <= b < len(grams) and a != b and b not in adj[a])
            adj[a].add(b)
            adj[b].add(a)
    require(len(grams) == len(adj) == 5189 and sum(map(len, adj.values())) == 6620)
    parts = sorted({tuple(sorted({i} | ns)) for i, ns in adj.items()})
    require(all(adj[i] == set(t) - {i} for t in parts for i in t))
    require(Counter(map(len, parts)) == {2: 1879, 3: 477})
    return {x[0]: (x, tuple(grams[i] for i in x)) for x in parts}


if __name__ == '__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    components = load()
    print('Checked 10 original files and 5,189 matrices.')
    print('All 3,310 edges in', len(components), 'complete components.')
    print('Components by size', sorted(Counter(len(k) for k,_ in components.values()).items()))
