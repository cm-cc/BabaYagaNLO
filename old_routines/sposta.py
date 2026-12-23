#!/usr/bin/env python3
"""Sposta in old_routines/ le routine e i file non usati di BabaYaga.

uso:  python3 sposta_inutilizzati.py CARTELLA_BABAYAGA lista1.txt lista2.txt   (le due liste in qualsiasi ordine)

- file interi non usati  -> old_routines/<stesso percorso>
- routine non usate      -> tolte dal file e messe in old_routines/<stesso percorso del file>
                            (es. old_routines/phasespace.F contiene le routine tolte da phasespace.F)
- Makefile: toglie le dipendenze dai file spostati (pv_collier_r2.F, pipirad/hard/*.F)
Nulla viene cancellato.
"""
import os, re, sys, shutil

root, a, b = sys.argv[1:4]
def sembra_file(p):   # la lista dei file ha percorsi/estensioni, quella delle routine no
    righe = [x.strip() for x in open(p) if x.strip()]
    return sum(('/' in x or re.search(r'\.(F|f|c|h)$', x) is not None) for x in righe) > len(righe) / 2
f_file, f_routine = (a, b) if sembra_file(a) else (b, a)
print('lista file   :', f_file); print('lista routine:', f_routine)
old = os.path.join(root, 'old_routines')
os.makedirs(old, exist_ok=True)
names = {x.strip().lower() for x in open(f_routine) if x.strip()}
cnames = {n for n in names if n.endswith('_')}          # funzioni C (nome col _)

# 1) file interi
nfile = 0
for rel in (x.strip() for x in open(f_file) if x.strip()):
    src = os.path.join(root, rel)
    if os.path.exists(src):
        dst = os.path.join(old, rel)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.move(src, dst); nfile += 1
for d, _, _ in sorted(os.walk(root), reverse=True):       # cartelle rimaste vuote
    if d != root and not d.startswith(old) and not os.listdir(d):
        os.rmdir(d)

# 2) routine
hdr  = re.compile(r'^[ \t]+[^!]*?\b(subroutine|function)\s+([a-z0-9_]+)', re.I)
endl = re.compile(r'^[ \t]+end\s*((subroutine|function)\s*[a-z0-9_]*)?\s*(!.*)?$', re.I)
cdef = re.compile(r'^[A-Za-z_][\w\s\*]*?\b(\w+)\s*\(([^;]*)$')
moved = set()
for d, dirs, files in os.walk(root):
    if d.startswith(old) or any(x in d for x in ('LoopTools', 'collier', 'recolas')):
        continue
    for fn in files:
        if not fn.endswith(('.F', '.f', '.c')):
            continue
        path = os.path.join(d, fn)
        L = open(path, errors='replace').read().split('\n')
        keep, gone, i = [], [], 0
        while i < len(L):
            l = L[i]
            if fn.endswith('.c'):
                m = cdef.match(l)
                if m and not l.startswith(' ') and (m.group(1).lower() in cnames or m.group(1).lower() in names):
                    j, depth, seen = i, 0, False
                    while j < len(L):
                        depth += L[j].count('{') - L[j].count('}')
                        seen |= '{' in L[j]
                        if seen and depth == 0: break
                        j += 1
                    gone += L[i:j+1] + ['']; moved.add(m.group(1).lower()); i = j + 1; continue
            else:
                m = hdr.match(l) if l[:1] not in 'cC*!#' else None
                if m and m.group(2).lower() in names and not re.match(r'^\s+end', l, re.I):
                    # banner di commento subito sopra la routine: va via con lei
                    k = len(keep)
                    while k > 0 and (not keep[k-1].strip() or keep[k-1][:1] in 'cC*!'):
                        k -= 1
                    while k < len(keep) and not keep[k].strip():   # le righe vuote prima del banner restano
                        k += 1
                    banner = keep[k:]; del keep[k:]
                    gone += banner
                    j = i + 1
                    while j < len(L) and not (L[j][:1] not in 'cC*!#' and endl.match(L[j])): j += 1
                    gone += L[i:j+1] + ['']; moved.add(m.group(2).lower()); i = j + 1; continue
            keep.append(l); i += 1
        if gone:
            rel = os.path.relpath(path, root)
            dst = os.path.join(old, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            with open(dst, 'a') as o:
                o.write('\n'.join(gone) + '\n')
            while keep and not keep[0].strip():      # righe vuote all'inizio
                keep.pop(0)
            open(path, 'w').write('\n'.join(keep))

# 2a) blocchi di commenti c$$$ con piu' di 3 righe consecutive -> old_routines/<file>.c$$$
cblk = re.compile(r'^[cC]\$\$\$')
nblk = nrig = 0
for d, _, files in os.walk(root):
    if d.startswith(old) or any(x in d for x in ('LoopTools', 'collier', 'recolas')):
        continue
    for fn in files:
        if not fn.endswith(('.F', '.f')):
            continue
        p = os.path.join(d, fn)
        L = open(p, errors='replace').read().split('\n')
        keep, gone, i = [], [], 0
        while i < len(L):
            j = i
            while j < len(L) and cblk.match(L[j]): j += 1
            if j - i > 3:
                gone += ['c ---- %s, righe %d-%d' % (os.path.relpath(p, root), i + 1, j)] + L[i:j] + ['']
                nblk += 1; nrig += j - i; i = j
            elif j > i:
                keep += L[i:j]; i = j
            else:
                keep.append(L[i]); i += 1
        if gone:
            dst = os.path.join(old, os.path.relpath(p, root)) + '.c$$$'
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            with open(dst, 'a') as o: o.write('\n'.join(gone) + '\n')
            open(p, 'w').write('\n'.join(keep))
print(f'blocchi c$$$ spostati: {nblk} ({nrig} righe)')

# 2b) righe vuote all'inizio di ogni sorgente (BabaYaga e old_routines; librerie escluse)
nvuote = 0
for d, _, files in os.walk(root):
    if any(x in d for x in ('LoopTools', 'collier', 'recolas')):
        continue
    for fn in files:
        if fn.endswith(('.F', '.f', '.c', '.h')):
            p = os.path.join(d, fn)
            L = open(p, errors='replace').read().split('\n')
            k = 0
            while k < len(L) - 1 and not L[k].strip(): k += 1
            if k:
                open(p, 'w').write('\n'.join(L[k:])); nvuote += 1
print('file a cui ho tolto righe vuote iniziali:', nvuote)

# 3) Makefile
for mk in [f for f in os.listdir(root) if f.startswith('Makefile')]:
    p = os.path.join(root, mk); s = open(p).read(); s0 = s
    s = s.replace(' pipirad/hard/*.F', '')
    s = s.replace(' dalhadthigh17.F', '')
    s = re.sub(r'\s*\\\n\s*\$\(BHDIR\)/pv_collier_r2\.F', '', s)
    if s != s0: open(p, 'w').write(s); print('sistemato', mk)

print(f'file spostati: {nfile}')
print(f'routine spostate: {len(moved)}')
miss = sorted(n for n in names - moved if n+'_' not in moved and n.rstrip('_') not in moved and n != 'stat_print')
if miss: print('routine non trovate (gia\' tolte o con ENTRY):', miss)
