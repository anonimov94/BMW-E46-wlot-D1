# Przenosi otwor i kanal z rysunku (miks.py) oraz obrys lampy (obrys.py) do generatora 3D.
import json,os,sys
s=open('miks.py',encoding='utf8').read();exec(s[:s.index("EXIT=np")])
from obrys import *
D=sys.argv[1] if len(sys.argv)>1 else os.path.join('..','..','generator','dane')
P=rs(c['sh'],90)[::-1]
u=lambda x:round(x/1000-1.115-.00075,5);z=lambda y:round(y/1000+.586+.00025,5)
f=os.path.join(D,'parametry.json');J=json.load(open(f))
J[0]['poly']=[[round((x-.75-266)*1.08,2),round((y+.25-63)*1.01,2)] for x,y in P];J[0]['ch']=[[u(a),z(b)] for a,b in c['cr'][0][0]]
json.dump(J,open(f,'w'),indent=1)
json.dump(dict(L=[[u(a),z(b)] for a,b in R_LEWA],S=[[u(a),z(b)] for a,b in R_SZEW],D=[[u(a),z(b)] for a,b in R_DOL]),open(os.path.join(D,'obrys.json'),'w'))
print('Zapisano parametry.json i obrys.json w',D)
