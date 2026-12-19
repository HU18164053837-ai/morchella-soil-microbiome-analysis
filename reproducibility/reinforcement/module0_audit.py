from common import *
from openpyxl import load_workbook
from zipfile import ZipFile
import os
soilfiles=[Path(os.environ['MORCHELLA_SOIL_WORKBOOK'])] if 'MORCHELLA_SOIL_WORKBOOK' in os.environ else []
assert len(soilfiles)==1, 'Set MORCHELLA_SOIL_WORKBOOK for original-workbook audit; the released processed soil input is already available.'
soil=soilfiles[0]
sheet=load_workbook(soil,read_only=True,data_only=True).worksheets[0]
rows=list(sheet.values)
variables=['pH','Total N','Total P','Total K','Available N','Available P','Available K','Organic matter']
units=['unitless','g/kg','g/kg','g/kg','g/kg','mg/kg','mg/kg','g/kg']
m,*_=cohort('local')
measure=pd.DataFrame([(r[1],*r[2:10]) for r in rows if r[1] in m.index],columns=['sample',*variables]).set_index('sample').reindex(m.index)
assert measure.index.is_unique and measure.notna().all().all() and len(measure)==18
save(measure.reset_index().assign(stage=m.stage.values,greenhouse=m.greenhouse.values,pair=m.pair.values),'Soil_Verified_Input')
save(dict(variable=variables,unit=units,workbook_label=list(rows[1][2:10])),'Soil_Variable_Units')
official=OUT/'FungalTraits_Polme2020_TableS1.xlsx'
with ZipFile(official) as z: assert z.testzip() is None
traits=pd.read_excel(official,sheet_name='data')
assert {'GENUS','primary_lifestyle'}<=set(traits)
mirror=OUT/'FungalTraits_Polme2020_TableS1_GloBI.csv'
other=pd.read_csv(mirror)
def keymap(frame):
    cols={str(x).strip().lower():x for x in frame}
    return set(zip(frame[cols['genus']].fillna('').astype(str).str.strip(),frame[cols['primary_lifestyle']].fillna('').astype(str).str.strip()))
a,b=keymap(traits),keymap(other)
assert a==b or (a-{('','')})==(b-{('','')}),(len(a-b),len(b-a))
save([dict(path=str(soil),structure=f'Sheet1 {len(rows)}×{len(rows[1])}; 18 matched sample rows × 8 measurements',core_overlap=18,missing_measurements=int(measure.isna().sum().sum()),sha256=sha(soil)),
      dict(path=str(official),structure=f'data {len(traits)}×{len(traits.columns)}; genus/lifestyle agrees with pinned GloBI transcription',core_overlap='not applicable',missing_measurements=int(traits.primary_lifestyle.isna().sum()),sha256=sha(official)),
      dict(path=str(mirror),structure=f'{len(other)}×{len(other.columns)}',sha256=sha(mirror))],'Input_Audit')
print('Audit passed',len(measure),len(traits),len(a),sha(official))
