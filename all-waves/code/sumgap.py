"""Summary of seggap.jsonl: all intervals pass, no gap between log(sigma) = -25.99 and -9.25."""
import json

rows = sorted((json.loads(line) for line in open('seggap.jsonl')), key=lambda r: r['wc'])
print('intervals', len(rows), 'all pass', all(r['ok'] for r in rows))
print('F <=', max(r['Fh'] for r in rows), ' interpolation <=', max(r['interp'] for r in rows),
      ' error in F^2 <=', max(r['errF2'] for r in rows), ' lambda <=', max(r['lam'] for r in rows),
      ' s <=', max(r['s'] for r in rows))
print('contiguous', all(b['wc'] - b['hw'] <= a['wc'] + a['hw'] for a, b in zip(rows, rows[1:])))
print('range', rows[0]['wc'] - rows[0]['hw'], rows[-1]['wc'] + rows[-1]['hw'])
