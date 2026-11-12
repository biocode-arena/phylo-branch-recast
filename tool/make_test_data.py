#!/usr/bin/env python3
"""Generate deterministic synthetic stress inputs; no true tree is read."""
import argparse
from pathlib import Path
import random

p = argparse.ArgumentParser()
p.add_argument('mini_alignment')
p.add_argument('output_directory')
p.add_argument('--large', action='store_true')
p.add_argument('--long-protein', action='store_true')
args = p.parse_args()
out = Path(args.output_directory)
out.mkdir(parents=True, exist_ok=True)
seqs = []
for line in Path(args.mini_alignment).read_text().splitlines():
    if line.startswith('>'):
        seqs.append('')
    else:
        seqs[-1] += line.strip()

def write(name, rows):
    with (out / (name + '.fasta')).open('w') as f:
        for label, seq in rows:
            f.write('>' + label + '\n' + seq + '\n')

r = random.Random(941)
def dna1000():
    for i in range(1000):
        s = [r.choice('ACGT') if r.random() < .015 else c for c in seqs[i % len(seqs)]]
        for j in range(0, len(s), 25):
            if r.random() < .68:
                s[j:j+25] = ['-'] * len(s[j:j+25])
        yield f'synthetic_{i}', ''.join(s)
write('dna1000', dna1000())
alphabet = 'ARNDCQEGHILKMFPSTWYV'
bases = [''.join(r.choices(alphabet, k=300)) for _ in range(10)]
write('protein60', ((f'protein_{i}', ''.join('-' if r.random() < .35 else r.choice(alphabet) if r.random() < .15 else c for c in bases[i//6])) for i in range(60)))

cases = {
    'single': [("one taxon:'x'", 'ACGTACGT')],
    'duplicates': [("A :'quoted'", 'ACGTACGT'), ('second_A', 'ACGTACGT'), ('B;name', 'TGCATGCA'), ('second_B', 'TGCATGCA'), ('third_B', 'TGCATGCA')],
    'three': [(str(i), s) for i, s in enumerate(['ACGTACGT', 'ACGTTCGT', 'CCGTACGA'])],
    'missing': [(f'missing_{i}', '-N?X.N?-') for i in range(1000)],
    'duplicates_mixed': [(f'row_{i}', ['ACGTACGT', 'ACGTACGA', 'AGGTACGA', 'AAGTACGA', 'GGGTACGA'][i % 5]) for i in range(23)],
}
for name, rows in cases.items():
    write(name, rows)

mini_names = [line[1:] for line in Path(args.mini_alignment).read_text().splitlines() if line.startswith('>')]
write('private-columns', ((name, seqs[i] + '-' * (i * 8) + 'ACGTACGT' + '-' * ((len(seqs) - i - 1) * 8) + '-' * 200) for i, name in enumerate(mini_names)))
write('private-only', ((f'private_{i}', '-' * (i * 20) + 'ACGT' * 5 + '-' * ((19 - i) * 20)) for i in range(20)))
write('blind-sample', ((name, ''.join('-' if j % 50 == 0 else c for j, c in enumerate(seqs[i]))) for i, name in enumerate(mini_names)))
for source, target, group in [(Path(args.mini_alignment), 'ambiguous-dna', {'A': 'R', 'C': 'Y', 'G': 'S', 'T': 'W'}), (out / 'protein60.fasta', 'ambiguous-protein', {'N': 'B', 'D': 'B', 'Q': 'Z', 'E': 'Z', 'I': 'J', 'L': 'J'})]:
    rows = []
    for line in source.read_text().splitlines():
        if line.startswith('>'):
            rows.append([line[1:], ''])
        else:
            rows[-1][1] += line.strip()
    write(target, ((name, ''.join(group.get(c, c) if (i * 7 + j) % 13 == 0 else c for j, c in enumerate(seq))) for i, (name, seq) in enumerate(rows)))
    if target == 'ambiguous-protein':
        write('private-protein', ((name, seq + '-' * (i * 20) + alphabet + '-' * ((len(rows) - i - 1) * 20) + '-' * 100) for i, (name, seq) in enumerate(rows)))

if args.large:
    r = random.Random(744)
    bases = [''.join(r.choices(alphabet, k=1281)) for _ in range(80)]
    def protein1000():
        for i in range(1000):
            s = [r.choice(alphabet) if r.random() < .04 else c for c in bases[i % 80]]
            for j in range(0, 1281, 30):
                if r.random() < .7:
                    s[j:j+30] = ['-'] * len(s[j:j+30])
            yield f'protein_large_{i}', ''.join(s)
    write('protein1000', protein1000())
    write('dna10000', ((f'dna_large_{i}', ''.join(r.choice('ACGT') if r.random() < .025 else c for c in (seqs[i % len(seqs)] * 2)[:1200])) for i in range(10000)))

if args.long_protein:
    r = random.Random(63375)
    bases = [''.join(r.choices(alphabet, k=41000)) for _ in range(40)]
    def long_protein():
        for i in range(500):
            s = [r.choice(alphabet) if r.random() < .025 else c for c in bases[i % 40]]
            for j in range(0, len(s), 100):
                if r.random() < .7:
                    s[j:j+100] = ['-'] * len(s[j:j+100])
            yield f'long_protein_{i}', ''.join(s)
    write('protein-long', long_protein())

print('Synthetic inputs written to', out)
