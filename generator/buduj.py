# Przebudowa wlotu z parametrow. Uruchamia go BUDUJ.bat (Python z Blendera).
import subprocess,sys,os,json
G=os.path.dirname(os.path.abspath(__file__));A=os.path.join(G,'dane');S=os.path.join(G,'skrypty');O=os.path.join(G,'wynik')
B=sys.argv[-1];SRC=os.path.join(G,'..','model','wlot_D1.blend');SRC=os.path.normpath(SRC)
os.makedirs(O,exist_ok=True);c=json.load(open(os.path.join(A,'parametry.json')))[0]
if c['name']!='D1_DYSZA':sys.exit('Nie zmieniaj pola name w parametry.json (musi byc D1_DYSZA).')
def run(f,*a):
    print('>>',f,flush=True)
    r=subprocess.run([B,'-b','--factory-startup','-P',os.path.join(S,f),'--',*a],capture_output=True,text=True,errors='ignore')
    L=[l[2:] for l in r.stdout.splitlines() if l.startswith('S ')]
    open(os.path.join(O,'log_'+f[:-3]+'.txt'),'w',encoding='utf8').write('\n'.join(L)+'\n\n'+r.stderr)
    if 'Traceback' in r.stderr or 'Traceback' in r.stdout:print(r.stderr[-1500:]);sys.exit('BLAD w '+f+' - szczegoly w wynik\\log_'+f[:-3]+'.txt')
    return L
if not os.path.exists(os.path.join(A,'scan.blend')):run('0_skany.py',SRC,A)
L=run('1_lampa.py','0',A)+run('2_uchwyty.py',A);run('3_podzial.py','%g'%(c['luz_kleju_mm']/1000),'%g'%c['ciecie_u'],A)
N=run('4_naprawa.py',A);E=run('5_eksport.py',A,O)
print('\nKONTROLA');ok=True
def test(t,w):
    global ok;ok&=bool(w);print(' [%s] %s'%('OK' if w else 'SPRAWDZ',t))
p=[l for l in L if l.startswith('D1_DYSZA baza')]
test('lampa: same quady, szczelna, bez samoprzeciec, bez kolizji',p and 'brzeg 0 nonman 0 SI 0' in p[0] and 'KOL 0' in p[0] and p[0].count('{4:')==2)
for n in ('D1_ramie_A','D1_ramie_B','D1_stopka'):
    q=[l for l in L if l.startswith(n+' ')];test(n+': szczelne, nie dotyka auta ani lampy',q and 'zle krawedzie 0 SI 0 kolizje auto 0 z lampa 0' in q[0])
for l in E:test('STL '+l,' zle 0 ' in l)
print('\nPliki do druku:',O);print('Wszystko w porzadku.' if ok else 'UWAGA: cos wymaga sprawdzenia, patrz logi w folderze wynik.')
