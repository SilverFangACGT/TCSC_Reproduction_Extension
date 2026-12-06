import sys,zipfile,xml.etree.ElementTree as ET
ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main','r':'http://schemas.openxmlformats.org/officeDocument/2006/relationships'}
def read(path, sheet):
    z=zipfile.ZipFile(path)
    ss=[''.join(t.text or '' for t in si.iter('{%s}t'%ns['m'])) for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si',ns)] if 'xl/sharedStrings.xml' in z.namelist() else []
    wb=ET.fromstring(z.read('xl/workbook.xml'))
    rels={r.get('Id'):r.get('Target') for r in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
    for s in wb.find('m:sheets',ns):
        if s.get('name')==sheet:
            t=rels[s.get('{%s}id'%ns['r'])].lstrip('/'); t=t if t.startswith('xl/') else 'xl/'+t
    def col(ref):
        c=''.join(ch for ch in ref if ch.isalpha()); n=0
        for ch in c: n=n*26+ord(ch)-64
        return n-1
    out=[]
    for row in ET.fromstring(z.read(t)).findall('.//m:row',ns):
        cells={}
        for c in row.findall('m:c',ns):
            v=c.find('m:v',ns); ty=c.get('t')
            if ty=='inlineStr': val=''.join(x.text or '' for x in c.iter('{%s}t'%ns['m']))
            elif v is None: val=''
            else: val=ss[int(v.text)] if ty=='s' else v.text
            cells[col(c.get('r'))]=val
        out.append([cells.get(i,'') for i in range(max(cells)+1)] if cells else [])
    return out
if __name__=='__main__':
    for r in read(sys.argv[1],sys.argv[2])[:int(sys.argv[3])]: print(r)
