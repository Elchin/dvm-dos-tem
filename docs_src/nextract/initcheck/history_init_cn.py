"""Read-only: walk git log --full-history of parameters/cmt_bgcsoil.txt and list every CMT whose init C/N lines changed (pre/post start C:N). Run from the repo root."""
import subprocess, sys
sys.path.insert(0, 'scripts/util')
import check_init_soil_cn as c
F = 'parameters/cmt_bgcsoil.txt'
log = subprocess.check_output(['git','log','--full-history','--format=%h|%ad|%an|%s','--date=short','--','parameters/cmt_bgcsoil.txt']).decode().splitlines()
print('commit,date,author,cmt,name,key_changes,pre_cn,post_cn')
for l in log:
    h, d, a, s = l.split('|', 3)
    try:
        post = {b['cmt']: b for b in c.parse_bgcsoil(c.read_text(F, h))}
        pre = {b['cmt']: b for b in c.parse_bgcsoil(c.read_text(F, h + '^'))}
    except Exception as e:
        print(h, 'ERR', e); continue
    for k, b in post.items():
        p = pre.get(k)
        if p is None:
            print('%s,%s,%s,%d,"%s",NEW,,%.2f' % (h, d, a, k, b['name'][:30], c.start_cn(b))); continue
        ch = [x for x in c.INIT_KEYS if abs(p[x]-b[x]) > 1e-9]
        if ch:
            print('%s,%s,%s,%d,"%s","%s",%.2f,%.2f' % (h, d, a, k, b['name'][:30], ' '.join('%s %g->%g' % (x, p[x], b[x]) for x in ch), c.start_cn(p), c.start_cn(b)))
    for k in pre:
        if k not in post:
            print('%s,%s,%s,%d,"%s",REMOVED,%.2f,' % (h, d, a, k, pre[k]['name'][:30], c.start_cn(pre[k])))
