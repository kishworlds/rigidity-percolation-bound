"""make_table.py -- print the LaTeX body of the table N_{o,c} (L=4) from code/results/check4_B4_p094.txt.
usage (from the repository root): python3 checks/make_table.py > checks/table_L4.tex"""
cnt = {}
for l in open('code/results/check4_B4_p094.txt'):
    t = l.split()
    if t and t[0] == 'cnt': cnt[(int(t[1]), int(t[2]))] = int(t[3])
os_ = sorted({o for o, c in cnt}); cs = range(0, 7)
fmt = lambda n: '{:,}'.format(n).replace(',', '\\,')
for o in os_:
    print(f'{o} & ' + ' & '.join(fmt(cnt[(o, c)]) if (o, c) in cnt else '' for c in cs) + ' \\\\')
print('\\midrule')
print('total & ' + ' & '.join(fmt(sum(n for (o, cc), n in cnt.items() if cc == c)) for c in cs) + ' \\\\')
print('% grand total', sum(cnt.values()))
