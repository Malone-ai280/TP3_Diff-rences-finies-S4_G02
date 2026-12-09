// Ondes : mode propre, convergence, impulsion et contre-exemple instable.
ici=get_absolute_file_path("CM03_ondes_experiences.sce");
if exists("ondes1d")==0 then exec(ici+"CM03_fonctions_Scilab.sci",-1);end
if exists("GRAPHIQUES")==0 then GRAPHIQUES=%f;end
sortie=ici+"resultats_ondes"+filesep();if ~isdir(sortie) then mkdir(sortie);end
deff("y=mode1(x)","y=sin(%pi*x)");
deff("y=pulse(x)","y=max(1-((x-.5)/.12).^2,0).^3");
deff("y=modeperturbe(x)","y=sin(%pi*x)+1d-6*sin(39*%pi*x)");
// Mode propre : solution exacte cos(pi*t)*sin(pi*x).
Ns=[20 40 80];tab=zeros(3,6);
for j=1:3
 N=Ns(j);[x,U,nu,H,dt,W]=ondes1d(N,.4,.8,mode1);
 er=norm(U-cos(%pi*.4)*sin(%pi*x),%inf);
 tab(j,1:5)=[N,1/N,dt,nu,er];
 assert_checktrue(nu<=1 & abs(H($,1)-.4)<1d-12 & max(abs(W([1,$],:)))<1d-12);
end
tab(1:2,6)=log(tab(1:2,5)./tab(2:3,5))/log(2);tab(3,6)=%nan;
assert_checktrue(and(abs(tab(1:2,6)-2)<.02));csvWrite(tab,sortie+"ondes_convergence.csv");
[x,U,nu,H,dt,W]=ondes1d(80,.75,.8,mode1);
prof=[x,mode1(x)];for T=[.25 .5 .75]
 [x,U,nu,H,dt,W]=ondes1d(80,T,.8,mode1);prof=[prof,U];
end
csvWrite(prof,sortie+"ondes_mode.csv");
// Impulsion compacte C2 ; avant t=0.2 les fronts n'atteignent pas les bords.
x=(0:200)'/200;profPulse=[x,pulse(x)];errPulse=[];
for T=[.05 .1 .15 .2]
 [x,U,nu,H,dt,W]=ondes1d(200,T,.8,pulse);exact=.5*(pulse(x-T)+pulse(x+T));
 profPulse=[profPulse,U];errPulse=[errPulse;T,norm(U-exact,%inf)];
end
csvWrite(profPulse,sortie+"ondes_impulsion.csv");csvWrite(errPulse,sortie+"ondes_impulsion_erreur.csv");
assert_checktrue(max(errPulse(:,2))<.02);
// Haute frequence N-1=39 ; meme donnee pour les deux essais.
[x,U,ns,Hs,dts,W]=ondes1d(40,1,.8,modeperturbe);
[x,U,ni,Hi,dti,W]=ondes1d(40,1,1.1,modeperturbe);
q=2-4*ni^2*sin(39*%pi/80)^2;amplification=(-q+sqrt(q^2-4))/2;
assert_checktrue(ni>1 & amplification>1 & Hi($,2)>1000);
csvWrite(Hs,sortie+"ondes_stable.csv");csvWrite(Hi,sortie+"ondes_instable.csv");
csvWrite([ns,dts,size(Hs,1)-1;ni,dti,size(Hi,1)-1],sortie+"ondes_courant.csv");
// Premier pas et cas limites : aucun demarrage par Euler en temps.
[x,U,nu,H,dt,W]=ondes1d(4,.2,.8,mode1);
assert_checktrue(abs(U(3)-(1+.32*(sqrt(2)-2)))<1d-12 & size(W,2)==2);
assert_checktrue(execstr("[x,U,nu,H,dt,W]=ondes1d(2,.4,.8,mode1)","errcatch")<>0);
assert_checktrue(execstr("[x,U,nu,H,dt,W]=ondes1d(20,0,.8,mode1)","errcatch")<>0);
deff("y=mauvais_bord(x)","y=ones(x)");
assert_checktrue(execstr("[x,U,nu,H,dt,W]=ondes1d(20,.4,.8,mauvais_bord)","errcatch")<>0);
mprintf("Ondes N,h,dt,nu,Einf,p\n");disp(tab);
mprintf("Ondes instables : nu=%f, facteur dominant=%f, norme finale=%e\n",ni,amplification,Hi($,2));
mprintf("ONDES_CM03_OK\n");
if GRAPHIQUES then
 scf(4);clf();plot(prof(:,1),prof(:,2:5));legend("t=0","t=.25","t=.5","t=.75");
 xtitle("Ondes : oscillation du mode propre","x","deplacement");xgrid();
 scf(5);clf();plot(profPulse(:,1),profPulse(:,2:6));legend("t=0","t=.05","t=.1","t=.15","t=.2");
 xtitle("Ondes : separation de l impulsion","x","deplacement");xgrid();
 scf(6);clf();plot2d("nl",Hs(:,1),Hs(:,2),2);plot2d("nl",Hi(:,1),Hi(:,2),5);
 legend("Courant stable","Courant instable");xtitle("Ondes : diagnostic de stabilite","t","norme maximale");xgrid();
 mprintf("ONDES_GRAPHIQUES_OK\n");
end
