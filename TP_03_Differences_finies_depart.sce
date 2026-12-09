// TP03 S4 -- squelette étudiant, à compléter. Scilab 6.x.
// Aucun résultat n'est fabriqué : les blocs incomplets échouent explicitement.
clear; clc;
function [x,U,rho]=poisson1d(N,f,alpha,beta)
    if size(N,"*")<>1 | ~isreal(N) | N<3 | N<>floor(N) | isnan(N) | isinf(N) then error("N doit etre un entier fini >=3"); end
    if size(alpha,"*")<>1 | ~isreal(alpha) | isnan(alpha) | isinf(alpha) then error("alpha doit etre reel fini"); end
    if size(beta,"*")<>1 | ~isreal(beta) | isnan(beta) | isinf(beta) then error("beta doit etre reel fini"); end
    h=1/N; x=(0:N)'*h; n=N-1;
    // TODO 1 : construire A=tridiag(-1,2,-1) et b=h^2*f(x intérieurs).
    // A est ici la matrice sans facteur 1/h^2 ; A_h=A/h^2.
    // Ajouter alpha et beta au bon endroit ; résoudre A\b.
    // Verifier que f(x(2:N)) est un vecteur reel fini de taille (N-1,1).
    error("TODO poisson1d : assemblage et résolution");
    // U=[alpha;Uint;beta]; rho=norm((A*Uint-b)/h^2,%inf);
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
        // TODO 2 : mise à jour simultanée des N-1 valeurs intérieures.
        error("TODO chaleurFTCS : compléter la mise à jour");
        // histoire(j+1,:)=[j*dt,norm(U,%inf)];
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
    // TODO : valider N,T,nucible et g, calculer h,m,dt,nu.
    // TODO : initialiser W(:,1), H(1,:) et le premier pas avec 1/2.
    // TODO : avancer en conservant deux niveaux anciens distincts.
    // TODO : imposer les bords et enregistrer tous les temps.
    error("TODO ondes1d : initialisation et recurrence centree");
endfunction
