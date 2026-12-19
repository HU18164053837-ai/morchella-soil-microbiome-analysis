from common import *
import os,re,csv
from openpyxl import load_workbook
def main():
    candidates=[]; counts={}; failed=[]
    pattern=re.compile(r'(?:physicochem|chemistry|soil[_ -]?(traits|properties|parameters|nutrients)|理化|土壤|养分|soil.{0,5}test|fungal.?traits)',re.I)
    fields=re.compile(r'(?:\bpH\b|有机质|电导率|全氮|速效钾|有效磷|organic.matter|available.phosphorus|primary_lifestyle)',re.I)
    for root,dirs,files in os.walk(Path(os.environ.get('MORCHELLA_AUDIT_ROOT',ROOT))):
        dirs[:]=[x for x in dirs if x not in {'.git','.mpl-cache','.plot_deps','__pycache__',OUT.name}]
        for n in files:
            p=Path(root)/n
            ext=p.suffix.lower()
            if ext not in {'.csv','.tsv','.xlsx','.xls','.xlsm'}: continue
            counts[ext]=counts.get(ext,0)+1
            try:
                if ext in {'.xlsx','.xlsm'}:
                    w=load_workbook(p,read_only=True,data_only=True)
                    heads=' '.join(str(tuple(s.values) if False else list(s.iter_rows(max_row=5,values_only=True))) for s in w)
                    structure='; '.join(f'{s.title} {s.max_row}×{s.max_column}' for s in w)
                    w.close()
                elif ext=='.xls':
                    if pattern.search(n): candidates.append(dict(path=str(p),structure='legacy workbook; filename candidate'))
                    continue
                else:
                    with p.open('rb') as f: heads=f.read(4096).decode('utf-8-sig',errors='replace')
                    structure='tabular text; leading 4 KiB screened'
                if pattern.search(n) or fields.search(heads): candidates.append(dict(path=str(p),structure=structure))
            except Exception as e: failed.append(dict(path=str(p),error=type(e).__name__))
    save(candidates,'Project_Chemistry_and_Trait_Search_Candidates')
    save([dict(extension=k,files=v) for k,v in counts.items()],'Project_Tabular_Search_Summary')
    if failed: save(failed,'Project_Tabular_Search_Read_Errors')
    print(counts,len(candidates),len(failed))
if __name__=='__main__':main()
