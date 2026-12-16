// TP03 S4 -- squelette étudiant, à compléter. Scilab 6.x.
// Aucun résultat n'est fabriqué : les blocs incomplets échouent explicitement.
clear; clc;
function [x,U,rho]=poisson1d(N,f,alpha,beta)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    A=2*eye(n,n)-diag(ones(n-1,1),1)-diag(ones(n-1,1),-1);
    fx=f(x(2:N));
    if size(fx,"*")<>n |~isreal(fx) | or(isnan(fx)) | or(isinf(fx)) then error("source invalide"); end
    b=h^2*fx(:);
    b(1)=b(1)+alpha; b($)=b($)+beta;
    Uint=A\b;
    U=[alpha;Uint;beta]; rho=norm((A*Uint-b)/h^2,%inf);
    
  
endfunction
function [x,U,r,histoire,dt]=chaleurFTCS(N,T,rcible,epsilon)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier >=3"); end
    if size(T,"*")<>1 | ~isreal(T) | T<=0 | isnan(T) | isinf(T) then error("T doit etre fini et strictement positif"); end
    if size(rcible,"*")<>1 | ~isreal(rcible) | rcible<=0 | isnan(rcible) | isinf(rcible) then error("rcible doit etre fini et strictement positif"); end
    if size(epsilon,"*")<>1 | ~isreal(epsilon) | isnan(epsilon) | isinf(epsilon) then error("epsilon doit etre un scalaire fini"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(rcible*h^2)); dt=T/m; r=dt/h^2;
    U=sin(%pi*x)+epsilon*sin((N-1)*%pi*x); U(1)=0; U($)=0;
    histoire=zeros(m+1,2); histoire(1,:)=[0,norm(U,%inf)];
    for j=1:m
        // Q6 : mise à jour simultanée (tableau distinct Unouveau, voisins ANCIENS)
        Unouveau=U;
        Unouveau(2:N)=U(2:N)+r*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        Unouveau(1)=0; Unouveau($)=0;      // bords imposés à chaque pas
        U=Unouveau;
        histoire(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction
// Les fonctions completes du CM sont dans CM03_fonctions_Scilab.sci.
// Les charger dans une session distincte pour comparer a votre propre code.
// Ne pas remplacer les sorties par les valeurs de reference.
// Transfert Q2 : u=1+2*x+sin(2*%pi*x), determiner source et bords.
// Ajouter les profils de chaleur aux temps 0,0.025,0.05,0.1.
// Commencer par les tests affine et quadratique du sujet.
// Puis construire le tableau N,h,Einf,E2h,p,rho pour N=[20 40 80].
// Ne pas effacer les tests de validation une fois qu'ils passent.

function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
    // Q11-Q14 : c=1, vitesse initiale nulle, bords fixes.
    if N<3 | N<>floor(N) | T<=0 | nucible<=0 then error("parametres invalides"); end
    h=1/N; x=(0:N)'*h;
    m=ceil(T/(nucible*h)); dt=T/m; nu=dt/h;
    U0=g(x);
    if or(size(U0)<>[N+1,1]) then error("taille de g invalide"); end
    if max(abs(U0([1,$])))>1d-12 then error("g incompatible avec les bords"); end
    U0(1)=0; U0($)=0;
    W=zeros(N+1,m+1); H=zeros(m+1,2);
    W(:,1)=U0; H(1,:)=[0,norm(U0,%inf)];
    // premier pas (vitesse initiale nulle) : facteur 1/2
    U=U0;
    U(2:N)=U0(2:N)+0.5*nu^2*(U0(1:N-1)-2*U0(2:N)+U0(3:N+1));
    W(:,2)=U; H(2,:)=[dt,norm(U,%inf)];
    ancien=U0;
    for j=2:m
        nouveau=U;
        nouveau(2:N)=2*U(2:N)-ancien(2:N)+nu^2*(U(1:N-1)-2*U(2:N)+U(3:N+1));
        nouveau(1)=0; nouveau($)=0;
        ancien=U; U=nouveau;
        W(:,j+1)=U; H(j+1,:)=[j*dt,norm(U,%inf)];
    end
endfunction
//    Tests Poisson : Q1 et Q2   
deff("y=f_zero(x)","y=0*x");
deff("y=f_deux(x)","y=2+0*x");
[x,U,rho]=poisson1d(4,f_deux,0,1);
disp(U');
if max(abs(U-[0;7/16;3/4;15/16;1]))>1d-12 then error("Q1 echoue"); end
mprintf("Q1 : OK\n");
for N=[4 10 20]
    [x,U,rho]=poisson1d(N,f_zero,1,3);
    e1=max(abs(U-(1+2*x)));
    [x,U,rho]=poisson1d(N,f_deux,0,1);
    e2=max(abs(U-(2*x-x.^2)));
    if e1>1d-10 | e2>1d-10 then error("Tests affine/quadratique echoue, N="+string(N)); end
    mprintf("N=%d : affine %.2e, quadratique %.2e : OK\n",N,e1,e2);
end
//    Q3 : convergence Poisson, u=sin(pi x)    
deff("y=f_sin(x)","y=%pi^2*sin(%pi*x)");
Ns=[20 40 80];
Einf=zeros(1,3); E2h=zeros(1,3); rhos=zeros(1,3);
for k=1:3
    N=Ns(k); h=1/N;
    [x,U,rho]=poisson1d(N,f_sin,0,0);
    e=U-sin(%pi*x);
    Einf(k)=max(abs(e));
    E2h(k)=sqrt(h*sum(e.^2));
    rhos(k)=rho;
end
p=[%nan, log(Einf(1:2)./Einf(2:3))/log(2)];
mprintf("   N      Einf        E2h        p      rho_inf\n");
for k=1:3
    mprintf("%4d  %.4e  %.4e  %6.4f  %.2e\n",Ns(k),Einf(k),E2h(k),p(k),rhos(k));
end
// ---- Figure 1 : erreur Poisson, log-log ----
hs=1 ./Ns;
Eref=Einf(1)*(hs/hs(1)).^2;
scf(1); clf();
plot2d(hs',[Einf' E2h' Eref'],style=[2,5,1],logflag="ll");
legend(["E_inf","E_2,h","pente 2"],"in_lower_right");
xtitle("Poisson 1D : erreur en fonction de h","h","erreur");
xs2png(1,"TP3_fig1_poisson.png");
mprintf("Figure 1 enregistree\n");

// ---- Transfert : u*=1+2x+sin(2 pi x), alpha=1, beta=3 ----
deff("y=f_transfert(x)","y=4*%pi^2*sin(2*%pi*x)");
Et=zeros(1,3);
for k=1:3
    N=Ns(k);
    [x,U,rho]=poisson1d(N,f_transfert,1,3);
    Et(k)=max(abs(U-(1+2*x+sin(2*%pi*x))));
    mprintf("Transfert N=%d : Einf=%.4e\n",N,Et(k));
end

// ---- CSV du tableau Q3 ----
M=[Ns' hs' Einf' E2h' p' rhos'];
csvWrite(M,"TP3_poisson.csv",",",".","%.6e");
mprintf("CSV enregistre\n");


// =====================================================================
// =================  Q5 -> Q9 : diffusion FTCS  =======================
// =====================================================================

// ---- Q5 : verification a la main, N=4, r=0.4, u0=sin(pi x) ----
// centre apres un pas : 1 + 0.4*(sqrt(2)/2 - 2 + sqrt(2)/2) = 0.2 + 0.4*sqrt(2)
Uq5=sin(%pi*(0:4)'/4);
c5=Uq5(3)+0.4*(Uq5(2)-2*Uq5(3)+Uq5(4));
mprintf("Q5 : centre apres un pas = %.10f (attendu 0.7656854249)\n",c5);
if abs(c5-0.7656854249)>1d-9 then error("Q5 echoue"); end

// ---- Q6 : tests de la mise a jour ----
function V=pas_correct(U,r)
    V=U;
    V(2:$-1)=U(2:$-1)+r*(U(1:$-2)-2*U(2:$-1)+U(3:$));
    V(1)=0; V($)=0;
endfunction
function V=pas_enplace(U,r)          // VOLONTAIREMENT ERRONE
    V=U;
    for i=2:size(V,"*")-1
        V(i)=V(i)+r*(V(i-1)-2*V(i)+V(i+1));   // V(i-1) est deja modifie
    end
endfunction
U0=[0;0;1;0;0];
Ua=pas_correct(pas_correct(U0,0.4),0.4);
Ub=pas_enplace(pas_enplace(U0,0.4),0.4);
mprintf("Q6 : centre au pas 2, schema correct = %.4f (attendu 0.36)\n",Ua(3));
mprintf("Q6 : centre au pas 2, mise a jour en place (erronee) = %.4f\n",Ub(3));
if abs(Ua(3)-0.36)>1d-12 then error("Q6 echoue : 0.36 attendu"); end
// test de la fonction chaleurFTCS : temps final et tailles
[x,V,r,H,dt]=chaleurFTCS(20,0.1,0.4,0);
mprintf("Q6 : r reel=%.6f, dt=%.6f, m=%d, temps final=%.12f\n",r,dt,size(H,1)-1,H($,1));
if abs(H($,1)-0.1)>1d-12 | size(H,2)<>2 | size(V,1)<>21 then error("Q6 : tailles ou temps final incorrects"); end
mprintf("Q6 : OK\n");

// ---- Q7 : N=20, T=0.1, rcible=0.4 ----
uex=exp(-%pi^2*0.1)*sin(%pi*x);
E7=max(abs(V-uex));
mprintf("Q7 : Einf a T=0.1 = %.4e ; min(U)=%.2e ; max(U)=%.4f\n",E7,min(V),max(V));
if min(V)<-1d-12 | max(V)>1+1d-12 then error("Q7 : principe du maximum viole"); end
temps=[0.025 0.05 0.1];
P=zeros(21,4); P(:,1)=sin(%pi*x);
for k=1:3
    [xx,Vk,rk,Hk,dtk]=chaleurFTCS(20,temps(k),0.4,0);
    P(:,k+1)=Vk;
    mprintf("Q7 : T=%.3f, r reel=%.6f, temps final=%.12f\n",temps(k),rk,Hk($,1));
end
// ---- Figure 3 : profils de diffusion + reference au temps final ----
scf(3); clf();
plot2d(x,P,style=[1,2,3,5]);
plot2d(x,uex,style=-9);
legend(["t=0","t=0.025","t=0.05","t=0.1 (FTCS)","t=0.1 (exacte)"],"in_upper_right");
xtitle("Diffusion 1D (FTCS, N=20, r=0.4) : profils a plusieurs temps","x","u");
xs2png(3,"TP3_fig3_profils.png");

// ---- Q8 : stable (rcible=0.4) contre instable (rcible=0.6), epsilon=1e-6 ----
N=20; T=0.1; eps8=1d-6;
Hs=list(); rr=zeros(1,2); cibles=[0.4 0.6];
for k=1:2
    [x,Wk,rk,Hk,dtk]=chaleurFTCS(N,T,cibles(k),eps8);
    mk=size(Hk,1)-1; rr(k)=rk;
    G19=1-4*rk*sin(19*%pi/(2*N))^2;
    G1 =1-4*rk*sin(1*%pi/(2*N))^2;
    uref=exp(-%pi^2*T)*sin(%pi*x)+eps8*exp(-(19*%pi)^2*T)*sin(19*%pi*x);
    mprintf("Q8 : rcible=%.1f -> m=%d, r=%.6f, G1=%.6f, G19=%.6f, |G19|^m=%.3e, Einf=%.3e, max|U|=%.3e\n",..
            cibles(k),mk,rk,G1,G19,abs(G19)^mk,max(abs(Wk-uref)),max(abs(Wk)));
    Hs(k)=Hk;
end
// ---- Figure 2 : normes max, stable et instable (axe y logarithmique) ----
scf(2); clf();
plot2d(Hs(1)(:,1),Hs(1)(:,2),style=2,logflag="nl");
plot2d(Hs(2)(:,1),Hs(2)(:,2),style=5);
legend(["stable r=0.4","INSTABLE r=0.597"],"in_upper_left");
xtitle("FTCS, donnee avec 1e-6*sin(19 pi x) : norme max","t","max|U|");
xs2png(2,"TP3_fig2_stabilite.png");
csvWrite([Hs(1)],"TP3_ftcs_stable_H.csv",",",".","%.6e");
csvWrite([Hs(2)],"TP3_ftcs_instable_H.csv",",",".","%.6e");   // contre-exemple a conserver

// ---- Q9 : convergence stable, epsilon=0, rcible=0.4, N=20,40,80 ----
Nq=[20 40 80]; E9=zeros(1,3); dts=zeros(1,3); rs=zeros(1,3); ms=zeros(1,3);
for k=1:3
    [x,Wk,rk,Hk,dtk]=chaleurFTCS(Nq(k),0.1,0.4,0);
    E9(k)=max(abs(Wk-exp(-%pi^2*0.1)*sin(%pi*x)));
    dts(k)=dtk; rs(k)=rk; ms(k)=size(Hk,1)-1;
end
p9=[%nan, log(E9(1:2)./E9(2:3))/log(2)];
mprintf("   N      h        dt        r       Einf       p\n");
for k=1:3
    mprintf("%4d  %.5f  %.3e  %.4f  %.4e  %6.4f\n",Nq(k),1/Nq(k),dts(k),rs(k),E9(k),p9(k));
end
csvWrite([Nq' (1 ./Nq)' dts' rs' E9' p9'],"TP3_ftcs_convergence.csv",",",".","%.6e");

// ---- Q11 : tests ondes ----
deff("y=mode1(x)","y=sin(%pi*x)");
deff("y=nulle(x)","y=0*x");
[x,U,nu,H,dt,W]=ondes1d(4,0.2,0.8,mode1);
mprintf("Q11 : centre=%.8f\n",U(3));   // attendu 0.81254834
disp(size(W)); disp(max(abs(W([1,$],:))));
[x,U,nu,H,dt,W]=ondes1d(4,0.2,0.8,nulle); disp(max(abs(W)));
deff("y=mauvais(x)","y=ones(x)");
if execstr("ondes1d(4,0.2,0.8,mauvais)","errcatch")==0 then error("bords non refuses"); end
mprintf("Q11 : OK\n");


// ---- Q12 : convergence et phase ----
Nw=[20 40 80]; Ew=zeros(1,3); dtw=zeros(1,3); nuw=zeros(1,3);
for k=1:3
    [x,U,nu,H,dt,W]=ondes1d(Nw(k),0.4,0.8,mode1);
    Ew(k)=max(abs(U-cos(%pi*0.4)*sin(%pi*x)));
    dtw(k)=dt; nuw(k)=nu;
end
pw=[%nan, log(Ew(1:2)./Ew(2:3))/log(2)];
tab=[Nw' (1 ./Nw)' dtw' nuw' Ew' pw'];
disp(tab);
csvWrite(tab,"TP3_ondes_convergence.csv",",",".","%.6e");

x=(0:80)'/80; P=sin(%pi*x);
for T=[0.25 0.5 0.75]
    [x,U,nu,H,dt,W]=ondes1d(80,T,0.8,mode1); P=[P U];
end
hw=1 ./Nw;
scf(4); clf();
subplot(1,2,1);
plot2d(hw',[Ew' (Ew(1)*(hw/hw(1)).^2)'],style=[2,5],logflag="ll");
legend(["E_inf","pente 2"],"in_lower_right");
xtitle("Ondes : convergence","h","erreur");
subplot(1,2,2);
plot2d(x,P,style=[1,2,3,5]);
legend(["t=0","t=0.25","t=0.5","t=0.75"],"in_lower_left");
xtitle("Ondes : mode propre","x","u");
xs2png(4,"TP3_fig4_ondes_mode.png");

// ---- Q13 : impulsion, centres 0.5 puis 0.4 ----
deff("y=pulse(x)","y=max(1-((x-0.5)/0.12).^2,0).^3");
deff("y=pulse2(x)","y=max(1-((x-0.4)/0.12).^2,0).^3");
x=(0:200)'/200;
scf(5); clf();
P=pulse(x); err=[];
for T=[0.05 0.1 0.15 0.2]
    [x,U,nu,H,dt,W]=ondes1d(200,T,0.8,pulse);
    P=[P U]; err=[err; T max(abs(U-0.5*(pulse(x-T)+pulse(x+T))))];
end
disp(err);
subplot(2,1,1); plot2d(x,P,style=[1,2,3,5,6]);
legend(["t=0","t=0.05","t=0.1","t=0.15","t=0.2"],"in_upper_right");
xtitle("Impulsion centree en 0.5","x","u");
csvWrite([x P],"TP3_impulsion05.csv",",",".","%.6e");
csvWrite(err,"TP3_impulsion05_erreur.csv",",",".","%.6e");

P=pulse2(x); err=[];
for T=[0.07 0.14 0.21 0.28]
    [x,U,nu,H,dt,W]=ondes1d(200,T,0.8,pulse2);
    ref=0.5*(pulse2(x-T)+pulse2(x+T));
    P=[P U]; err=[err; T max(abs(U-ref))];
end
disp(err);
subplot(2,1,2); plot2d(x,[P ref],style=[1,2,3,5,6,-9]);
legend(["t=0","t=0.07","t=0.14","t=0.21","t=0.28","reference t=0.28"],"in_upper_right");
xtitle("Impulsion centree en 0.4","x","u");
xs2png(5,"TP3_fig5_impulsion.png");
csvWrite([x P],"TP3_impulsion04.csv",",",".","%.6e");
csvWrite(err,"TP3_impulsion04_erreur.csv",",",".","%.6e");

// ---- Q14 : stable contre instable ----
deff("y=perturbe(x)","y=sin(%pi*x)+1d-6*sin(39*%pi*x)");
L=list(); c=[0.8 1.1];
for k=1:2
    [x,U,nu,H,dt,W]=ondes1d(40,1,c(k),perturbe);
    q=2-4*nu^2*sin(39*%pi/80)^2;
    mprintf("Q14 : cible=%.1f nu=%.6f m=%d max|racine|=%.4f norme finale=%.3e\n",c(k),nu,size(H,1)-1,max(abs(roots([1 -q 1]))),H($,2));
    L(k)=H;
end
scf(6); clf();
plot2d(L(1)(:,1),L(1)(:,2),style=2,logflag="nl");
plot2d(L(2)(:,1),L(2)(:,2),style=5);
legend(["stable nu=0.8","INSTABLE nu=1.081"],"in_upper_left");
xtitle("Ondes : norme max","t","max|U|");
xs2png(6,"TP3_fig6_ondes_stabilite.png");
csvWrite(L(1),"TP3_ondes_stable.csv",",",".","%.6e");
csvWrite(L(2),"TP3_ondes_instable.csv",",",".","%.6e");
