import matplotlib as mpl

INK='#18343F'
BLUE='#176D90'
ORANGE='#A96032'
TEAL='#3B837C'
PURPLE='#78639A'
GREY='#9AA9AF'
LIGHT='#E8EEEF'
SYSTEM=['#286B88','#A76B3E','#496E61']
STAGE=['#176D90','#AB632F','#4D8A75','#78639A']
COL=STAGE
MARK=['o','s','^','D']
GH={'GH2':'o','GH3':'s','GH4':'^'}
TAN={'C1':'o','C2':'s','NC':'^'}
MARKER=['#456E9B','#558977']
SCHEMATIC=['#45647C','#9E8053','#74A696']
TAXON_MAIN='#315D79'
TAXON_COLORS=['#519284','#B47245','#7F6C9E','#ABA662','#79A7AE','#B18697','#486A57','#CAA36C','#8494B8','#AC9BAF','#616F83','#C0C38A']
WITHIN='#9A6A49'
ACROSS='#285F7D'
NULL_FILL='#DDDCD5'
NULL_EDGE='#8B8A7D'
COVER={'ACK':'Pre','AM':'Myc','AP':'Prim','AS':'Fruit'}
def cover_label(s):
    return '–'.join(COVER.get(x,x) for x in s.split('–'))
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':7.2,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.62,'axes.labelsize':7.2,'axes.titlesize':8.2,
 'xtick.labelsize':6.5,'ytick.labelsize':6.5,'xtick.major.size':2.8,'ytick.major.size':2.8,
 'legend.fontsize':6.5,'legend.frameon':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white'})

