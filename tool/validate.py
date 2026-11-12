#!/usr/bin/env python3
"""Validate Newick syntax, branch lengths, taxon multiplicity and resolution."""
import math
import sys
from pathlib import Path

names = [line[1:].rstrip('\r\n') for line in Path(sys.argv[1]).read_text().splitlines() if line.startswith('>')]
text = Path(sys.argv[2]).read_text().strip()
pos = 0
leaves = []
degrees = []
sys.setrecursionlimit(100000)

def label():
    global pos
    if text[pos] == "'":
        pos += 1
        value = ''
        while True:
            if text[pos] == "'":
                pos += 1
                if pos >= len(text) or text[pos] != "'":
                    return value
            value += text[pos]
            pos += 1
    start = pos
    while pos < len(text) and text[pos] not in ':,();':
        pos += 1
    return text[start:pos]

def subtree(root=False):
    global pos
    if text[pos] == '(':
        pos += 1
        degree = 1
        subtree()
        while text[pos] == ',':
            pos += 1
            subtree()
            degree += 1
        assert text[pos] == ')'
        pos += 1
        degrees.append((root, degree))
    else:
        leaves.append(label())
    if pos < len(text) and text[pos] == ':':
        pos += 1
        start = pos
        while text[pos] not in ',();':
            pos += 1
        length = float(text[start:pos])
        assert math.isfinite(length) and length >= 0
    else:
        assert root, 'missing branch length'

subtree(True)
assert text[pos:] == ';'
assert sorted(leaves) == sorted(names), 'taxon mismatch'
assert len(set(leaves)) == len(leaves), 'duplicate taxon'
for root, degree in degrees:
    assert degree == (min(3, len(names)) if root else 2), 'unresolved node'
print(f'valid fully resolved tree: {len(names)} taxa')
