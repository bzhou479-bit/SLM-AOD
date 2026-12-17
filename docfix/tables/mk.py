import json,sys
def table(header, rows, hcol=True, rowcolors=None, cellcolors=None):
    rowcolors=rowcolors or {}; cellcolors=cellcolors or {}
    o=['<table header-row="true"%s>'%(' header-column="true"' if hcol else '')]
    o.append('<tr>\n'+'\n'.join('<td>%s</td>'%h for h in header)+'\n</tr>')
    for i,r in enumerate(rows):
        c=rowcolors.get(i)
        o.append('<tr%s>'%(' color="%s"'%c if c else ''))
        for j,v in enumerate(r):
            cc=cellcolors.get((i,j))
            o.append('<td%s>%s</td>'%(' color="%s"'%cc if cc else '',v))
        o.append('</tr>')
    o.append('</table>')
    return '\n'.join(o)
