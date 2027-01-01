from exact import read_pencils
data=read_pencils()
for name,c in sorted(data.items()):
    print(name,len(c['A']),len(c['ratio']),c['step'],name[0])
    for key in ['A','B']:
        for row in c[key]: print(*row)
    print(*c['ratio'])
