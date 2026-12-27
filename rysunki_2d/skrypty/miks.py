s=open('dysza.py',encoding='utf8').read();exec(s[:s.index("add('BAZA'")])
add('DYSZA DŁUGA Z JEDNYM KANAŁEM','',dict(xL=98,xR=317,zT=106.5,zB=20,tp=.52,til=.02),dict(n=1,amp=15,w=21,z0=50),D=16)
c=V[0];g=list(c['cr'][0]);g[0]=[(16,31),(48,45),(84,57),(120,62),(172,62)];g[2]=21;g[3]=21;g[4]=.62;g[5]=.38;c['cr']=[tuple(g)]
EXIT=np.array([(340+25.3*cos(a),64+33*sin(a)) for a in np.linspace(0,2*pi,480,False)])
sh=c['sh'];b=sh.bounds;A=sh.area*1.07/100;M=rs(sh,480)
plt.rcParams['font.family']='DejaVu Sans';FW,FH=16,11.6
fig=plt.figure(figsize=(FW,FH),dpi=120,facecolor='white')
fig.text(.5/FW,1-.6/FH,'DYSZA: długi otwór + jeden kanał',fontsize=30,weight='bold',color='#15181C',va='center')
fw=FW-1;fh=fw*(Z1-Z0)/(X1-X0);ax=fig.add_axes([.5/FW,(FH-1.1-fh)/FH,fw/FW,fh/FH]);ax.imshow(render(c),origin='lower',extent=(X0,X1,Z0,Z1),interpolation='lanczos',aspect='auto');ax.axis('off')
bw,bh=9.6,4.6;bx=fig.add_axes([.5/FW,.3/FH,bw/FW,bh/FH]);bx.set_xlim(-8,356);bx.set_ylim(-26,-26+364*bh/bw);bx.axis('off')
patch(bx,LAMP,fc='#F6F7F8',ec='#15181C',lw=2.4);mp=patch(bx,sh,fc='#DDE2E7',ec='none')
for t in np.linspace(0,1,11)[1:]:
    pa=PathPatch(pp(section(M,t,c)),fc='none',ec='#7B858F',lw=1.2);bx.add_patch(pa);pa.set_clip_path(mp)
z=cat(c['cr'][0][0],False);z=z[z[:,0]<b[0]+12];bx.plot(z[:,0],z[:,1],color='#2F6FB3',lw=2.6,ls=(0,(5,2)));patch(bx,sh,fc='none',ec='#E2542B',lw=3.4)
W_=(b[2]-b[0])*1.07;H_=b[3]-b[1]
for (p,q,t,xy,ha,va) in [((b[0],-15),(b[2],-15),'%.0f mm'%W_,((b[0]+b[2])/2,-19),'center','top'),((352,b[1]),(352,b[3]),'%.0f mm'%H_,(355,(b[1]+b[3])/2),'left','center')]:
    bx.annotate('',q,p,arrowprops=dict(arrowstyle='<->',color='#4A525B',lw=1.6),annotation_clip=False);bx.text(*xy,t,fontsize=17,ha=ha,va=va,color='#15181C',clip_on=False)
for k,(a_,v_) in enumerate([('otwór','%.0f × %.0f mm'%(W_,H_)),('pole','%.0f cm²'%A),('kanał','1, głębokość 15 mm'),('gardło','80%'),('promień krawędzi','15 mm'),('rura','fi 70')]):
    y=(4.1-k*.62)/FH;fig.text(11.1/FW,y,a_,fontsize=18,color='#4A525B',va='center');fig.text((FW-.5)/FW,y,v_,fontsize=18,weight='bold',color='#15181C',ha='right',va='center')
print('odstep',LAMP.exterior.distance(sh))
fig.savefig('Dysza dluga z kanalem 2D.png',dpi=120);print(W_,H_,A)
