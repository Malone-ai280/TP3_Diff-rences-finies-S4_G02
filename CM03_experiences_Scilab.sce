// CM03 : experiences entierement reproductibles. Aucun fichier externe requis.
// Executer dans Scilab : exec("CM03_experiences_Scilab.sce",-1)
// Pour les figures Scilab, definir GRAPHIQUES=%t dans la console avant exec.
// En console sans interface graphique, laisser GRAPHIQUES=%f.
ici=get_absolute_file_path("CM03_experiences_Scilab.sce");
exec(ici+"CM03_fonctions_Scilab.sci",-1);
if exists("GRAPHIQUES")==0 then GRAPHIQUES=%f; end
sortie=ici+"resultats_CM03"+filesep();
if ~isdir(sortie) then mkdir(sortie); end
deff("y=zero(x)","y=zeros(x)");
deff("y=deux(x)","y=2*ones(x)");
deff("y=sinus(x)","y=%pi^2*sin(%pi*x)");
// 1. Tests independants : affine et quadratique, bords non nuls.
for N=[4 10 20]
 [x,U,rho]=poisson1d(N,zero,1,3);
 assert_checktrue(norm(U-(1+2*x),%inf)<1d-10);
 [x,U,rho]=poisson1d(N,deux,0,1);
 assert_checktrue(norm(U-(2*x-x.^2),%inf)<1d-10);
end
// 2. Poisson sinusoidal : N,h,Einf,E2h,p,rho.
Ns=[20 40 80]; tab=zeros(3,6);
for j=1:3
 N=Ns(j); [x,U,rho]=poisson1d(N,sinus,0,0); er=U-sin(%pi*x);
 tab(j,1:4)=[N,1/N,norm(er,%inf),sqrt(sum(er(2:N).^2)/N)];tab(j,6)=rho;
 if N==20 then csvWrite([x,U,sin(%pi*x),er],sortie+"poisson_profil.csv");end
end
tab(1:2,5)=log(tab(1:2,3)./tab(2:3,3))/log(2);tab(3,5)=%nan;
assert_checktrue(and(abs(tab(1:2,5)-2)<0.01));
csvWrite(tab,sortie+"poisson_convergence.csv");
// 3. Chaleur lisse : profils a t=0,0.025,0.05,0.1.
x=(0:20)'/20; profils=[x,sin(%pi*x)];
for T=[0.025 0.05 0.1]
 [x,U,r,H,dt]=chaleurFTCS(20,T,0.4,0);profils=[profils,U];
end
csvWrite(profils,sortie+"chaleur_profils.csv");
// Convergence stable a T=0.1 ; epsilon=0, meme probleme sur chaque grille.
tabT=zeros(3,5);
for j=1:3
 N=Ns(j);[x,U,r,H,dt]=chaleurFTCS(N,0.1,0.4,0);
 er=norm(U-exp(-%pi^2*0.1)*sin(%pi*x),%inf);
 assert_checktrue(min(U)>-1d-12 & max(U)<=1+1d-12 & r<=0.5);
 tabT(j,1:4)=[N,r,dt,er];
end
tabT(1:2,5)=log(tabT(1:2,4)./tabT(2:3,4))/log(2);tabT(3,5)=%nan;
assert_checktrue(and(abs(tabT(1:2,5)-2)<0.03));
csvWrite(tabT,sortie+"chaleur_convergence.csv");
// 4. Haute frequence : comparaison de stabilite, non resultat physique.
[xs,Us,rs,Hs,dts]=chaleurFTCS(20,0.1,0.4,1d-6);
[xi,Ui,ri,Hi,dti]=chaleurFTCS(20,0.1,0.6,1d-6);
G=1-4*ri*sin(19*%pi/40)^2;
assert_checktrue(abs(Hi($,1)-0.1)<1d-14 & abs(G)>1 & Hi($,2)>100);
csvWrite(Hs,sortie+"FTCS_stable.csv");csvWrite(Hi,sortie+"FTCS_instable.csv");
csvWrite([rs,dts,size(Hs,1)-1;ri,dti,size(Hi,1)-1],sortie+"pas_de_temps.csv");
csvWrite([xi,Ui,Us],sortie+"contre_exemple_profil.csv");
// Verifier les petits calculs a la main presentes dans le CM et le TD.
B=[2 -1 0;-1 2 -1;0 -1 2];
assert_checktrue(norm(B\[1/8;1/8;9/8]-[7/16;3/4;15/16],%inf)<1d-12);
assert_checktrue(norm(B\[1.5;0.5;3.5]-[2.25;3;3.25],%inf)<1d-12);
V=[0;0;1;0;0];V1=V;V1(2:4)=V(2:4)+.4*(V(1:3)-2*V(2:4)+V(3:5));
V2=V1;V2(2:4)=V1(2:4)+.4*(V1(1:3)-2*V1(2:4)+V1(3:5));
assert_checktrue(norm(V1-[0;.4;.2;.4;0],%inf)<1d-12 & abs(V2(3)-.36)<1d-12);
[x,U,r,H,dt]=chaleurFTCS(4,.4/16,.4,0);
assert_checktrue(abs(U(3)-.765685424949238)<1d-12);
// Contrats et entrees invalides.
assert_checktrue(execstr("[x,U,rho]=poisson1d(%nan,zero,0,0)","errcatch")<>0);
assert_checktrue(execstr("[x,U,r,H,dt]=chaleurFTCS(20,0,.4,0)","errcatch")<>0);
mprintf("POISSON ET CHALEUR : TABLEAUX\n");disp(tab);disp(tabT);
mprintf("Contre-exemple : r=%f, G19=%f, norme finale=%e\n",ri,G,Hi($,2));
mprintf("CM03_EXPERIENCES_OK\n");
// Figures dans Scilab avec interface graphique uniquement.
if GRAPHIQUES then
 scf(1);clf();plot(profils(:,1),profils(:,2:5));
 xtitle("Chaleur : FTCS stable, r cible=0.4","x","u");
 legend("t=0","t=0.025","t=0.05","t=0.1");xgrid();
 scf(2);clf();plot2d("ll",tab(:,2),[tab(:,3),tab(1,3)*(tab(:,2)/tab(1,2)).^2]);
 xtitle("Poisson : convergence spatiale","h","erreur maximale");legend("erreur","pente 2");xgrid();
 scf(3);clf();plot2d("nl",Hs(:,1),Hs(:,2),2);plot2d("nl",Hi(:,1),Hi(:,2),5);
 xtitle("FTCS : norme maximale, echelle logarithmique","t","norme max");
 legend("stable r proche de 0.4","instable r proche de 0.6");xgrid();
end

// Troisieme probleme classique : ondes.
exec(ici+"CM03_ondes_experiences.sce",-1);
