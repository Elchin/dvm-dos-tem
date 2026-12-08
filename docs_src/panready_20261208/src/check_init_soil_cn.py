#!/usr/bin/env python
"""
Read-only check of the initial soil C:N implied by cmt_bgcsoil.txt.

Background
----------
``Soil_Bgc::initializeState`` (src/Soil_Bgc.cpp, ~1910-1957) gives every soil
layer organic N as::

    ORGN[il] = initsoln * C[il] / (initshlwc + initdeepc + initminec)

so every layer, organic and mineral, starts at one uniform C:N::

    start C:N = (initshlwc + initdeepc + initminec) / initsoln

If a calibration raises one of the initial C pools (e.g. ``initminec`` for the
5 m deep-carbon column, commits b8f142f6 and 99cb5928) without rescaling
``initsoln``, the same N is spread over more C and the start C:N rises. With an
ORGN turnover time of order 10^4 yr the start N is effectively part of the
equilibrium definition, so this has to be checked before regional or
pan-Arctic runs. See docs_src/PREFLIGHT_init_soil_cn.md.

This script never writes anything. It parses the parameter file (from the work
tree, any file, or any git revision via ``git show``), prints the four init
pools and the implied start C:N for every CMT, flags values outside a plausible
range and, given a reference revision, prints the ``initsoln`` that would
restore the reference C:N with today's C pools.

Plausible range
---------------
Default 8 <= C:N <= 40 (``--min-cn`` / ``--max-cn``). The profile-weighted C:N
of arctic and boreal soils is dominated by the mineral and humic horizons, which
sit at roughly 15-35 (e.g. Hugelius et al. 2013; Melvin et al. 2015; Ping et al.
2008); fibric peat can be 40-80, but a *uniform* whole-profile start is
weighted by C mass, so values above 40 almost always mean the C pools were
changed without N. Bogs and fens may legitimately sit higher; list such CMTs
with ``--allow`` once the value is confirmed by whoever calibrated them.

Examples
--------
Report for the work tree::

    python scripts/util/check_init_soil_cn.py

Compare with the state before 99cb5928 and show the restoring initsoln::

    python scripts/util/check_init_soil_cn.py --ref-rev 99cb5928^

Use as a test (exit 1 if any non-allowed CMT is flagged)::

    python scripts/util/check_init_soil_cn.py --strict

Any revision, a subset of CMTs, CSV output::

    python scripts/util/check_init_soil_cn.py --rev e9cb2cc6 --cmts 6 31 --csv
"""

from __future__ import print_function

import argparse
import os
import re
import subprocess
import sys
import textwrap

INIT_KEYS = ('initshlwc', 'initdeepc', 'initminec', 'initsoln')
DEFAULT_FILE = 'parameters/cmt_bgcsoil.txt'

CMT_RE = re.compile(r'^\s*//\s*CMT(\d+)\s*//\s*(.*?)\s*(//.*)?$')
VAL_RE = re.compile(r'^\s*([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\s*//\s*(init\w+)\s*:')


def repo_root():
  here = os.path.dirname(os.path.abspath(__file__))
  return os.path.abspath(os.path.join(here, '..', '..'))


def read_text(path=None, rev=None):
  '''Return the parameter file text from a path or a git revision (read-only).'''
  if rev is not None:
    rel = path if path else DEFAULT_FILE
    out = subprocess.check_output(['git', '-C', repo_root(), 'show',
                                   '{}:{}'.format(rev, rel)])
    return out.decode('utf-8', 'replace')
  if path is None:
    path = os.path.join(repo_root(), DEFAULT_FILE)
  with open(path) as f:
    return f.read()


def parse_bgcsoil(text):
  '''
  Parse cmt_bgcsoil.txt text into an ordered list of dicts:
  {'cmt': int, 'name': str, 'line': int, initshlwc..initsoln: float}.

  >>> t = "// CMT06 // Wet sedge\\n3079.0 // initshlwc:\\n7703.0 // initdeepc:\\n"
  >>> t += "175000.0 // initminec:\\n2206.0 // initsoln:\\n"
  >>> b = parse_bgcsoil(t)[0]
  >>> b['cmt'], round(start_cn(b), 1)
  (6, 84.2)
  '''
  blocks = []
  cur = None
  for i, line in enumerate(text.splitlines(), 1):
    m = CMT_RE.match(line)
    if m:
      cur = {'cmt': int(m.group(1)), 'name': m.group(2).strip(), 'line': i}
      blocks.append(cur)
      continue
    if cur is None:
      continue
    v = VAL_RE.match(line)
    if v and v.group(2) in INIT_KEYS and v.group(2) not in cur:
      cur[v.group(2)] = float(v.group(1))
      cur[v.group(2) + '_line'] = i
  return [b for b in blocks if all(k in b for k in INIT_KEYS)]


def total_c(b):
  return b['initshlwc'] + b['initdeepc'] + b['initminec']


def start_cn(b):
  return total_c(b) / b['initsoln'] if b['initsoln'] > 0 else float('inf')


def cmdline():
  p = argparse.ArgumentParser(
      formatter_class=argparse.RawDescriptionHelpFormatter,
      description=textwrap.dedent(__doc__.split('Examples')[0]),
      epilog='Examples' + __doc__.split('Examples')[1])
  p.add_argument('--file', default=None,
                 help='parameter file (default: <repo>/%s; with --rev a repo-relative path)' % DEFAULT_FILE)
  p.add_argument('--rev', default=None, help='read the file at this git revision instead of the work tree')
  p.add_argument('--ref-rev', default=None,
                 help='reference revision (e.g. 99cb5928^): show its C:N and the initsoln that restores it')
  p.add_argument('--min-cn', type=float, default=8.0, help='lower plausible start C:N (default 8)')
  p.add_argument('--max-cn', type=float, default=40.0, help='upper plausible start C:N (default 40)')
  p.add_argument('--allow', type=int, nargs='*', default=[],
                 help='CMT numbers whose out-of-range start C:N is confirmed (reported, not failed)')
  p.add_argument('--cmts', type=int, nargs='*', default=None, help='only these CMT numbers')
  p.add_argument('--csv', action='store_true', help='CSV output')
  p.add_argument('--strict', action='store_true', help='exit 1 if any non-allowed CMT is flagged')
  return p.parse_args()


def main():
  a = cmdline()
  blocks = parse_bgcsoil(read_text(a.file, a.rev))
  if not blocks:
    print('ERROR: no CMT blocks with all of %s found' % (INIT_KEYS,), file=sys.stderr)
    return 2
  ref = {}
  if a.ref_rev:
    ref = dict((b['cmt'], b) for b in parse_bgcsoil(read_text(a.file, a.ref_rev)))
  if a.cmts:
    blocks = [b for b in blocks if b['cmt'] in a.cmts]

  cols = ['cmt', 'name', 'initshlwc', 'initdeepc', 'initminec', 'initsoln', 'start_cn', 'flag']
  if a.ref_rev:
    cols += ['ref_start_cn', 'initsoln_restoring_ref']
  rows = []
  nfail = 0
  for b in blocks:
    cn = start_cn(b)
    flag = ''
    if cn > a.max_cn:
      flag = 'HIGH'
    elif cn < a.min_cn:
      flag = 'LOW'
    if flag and b['cmt'] in a.allow:
      flag += '(allowed)'
    elif flag:
      nfail += 1
    r = [b['cmt'], b['name'][:34], b['initshlwc'], b['initdeepc'], b['initminec'],
         b['initsoln'], cn, flag]
    if a.ref_rev:
      rb = ref.get(b['cmt'])
      if rb is None:
        r += ['', '']
      else:
        rcn = start_cn(rb)
        changed = abs(rcn - cn) > 1e-6
        r += [rcn, total_c(b) / rcn if changed else '']
    rows.append(r)

  def fmt(x):
    if isinstance(x, float):
      return '%.1f' % x if abs(x) >= 100 else '%.2f' % x
    return str(x)

  src = a.rev if a.rev else (a.file or DEFAULT_FILE)
  if a.csv:
    print(','.join(cols))
    for r in rows:
      print(','.join('"%s"' % x if isinstance(x, str) and ',' in x else fmt(x) for x in r))
  else:
    print('start C:N = (initshlwc + initdeepc + initminec) / initsoln   source: %s%s' %
          (src, ('   reference: ' + a.ref_rev) if a.ref_rev else ''))
    print('plausible range %.0f-%.0f%s' % (a.min_cn, a.max_cn,
          ('; allowed: ' + ' '.join(str(c) for c in a.allow)) if a.allow else ''))
    w = [4, 34, 10, 10, 10, 9, 8, 12, 8, 10][:len(cols)]
    hdr = ['CMT', 'name', 'shlwc', 'deepc', 'minec', 'soln', 'C:N', 'flag', 'ref C:N', 'soln->ref'][:len(cols)]
    print('  '.join(h.rjust(n) if i != 1 else h.ljust(n) for i, (h, n) in enumerate(zip(hdr, w))))
    for r in rows:
      print('  '.join(fmt(x).rjust(n) if i != 1 else fmt(x).ljust(n)
                      for i, (x, n) in enumerate(zip(r, w))))
    print('%d CMT(s) checked, %d flagged outside %.0f-%.0f (not allowed)' %
          (len(rows), nfail, a.min_cn, a.max_cn))
  if a.strict and nfail:
    return 1
  return 0


if __name__ == '__main__':
  sys.exit(main())
