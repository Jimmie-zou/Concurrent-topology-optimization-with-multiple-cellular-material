function Con_sandwich_exp%(Macro_struct, Micro_struct, penal, rmin)

Macro_struct = [8, 5, 80, 50, 0.6];
Micro_struct = [0.1, 0.1, 40, 40, 0.4]; penal = 3; rmin = 5; er=0.03; vol=1;
%% USER-DEFINED LOOP PARAMETERS
maxloop = 120; E0 = 1; Emin = 1e-9; nu = 0.3;
Macro.length = Macro_struct(1); Macro.width = Macro_struct(2);
Micro.length = Micro_struct(1); Micro.width = Micro_struct(2);
Macro.nelx   = Macro_struct(3); Macro.nely  = Macro_struct(4);
Micro.nelx   = Micro_struct(3); Micro.nely  = Micro_struct(4);
Macro.Vol    = Macro_struct(5); Micro.Vol   = Micro_struct(5);
Macro.Elex = Macro.length/Macro.nelx; Macro.Eley = Macro.width/Macro.nely;
Macro.nele = Macro.nelx*Macro.nely;   Micro.nele = Micro.nelx*Micro.nely;
Macro.ndof = 2*(Macro.nelx+1)*(Macro.nely+1);
% PREPARE FINITE ELEMENT ANALYSIS
[load_x, load_y] = meshgrid(Macro.nelx, Macro.nely/2);
loadnid  = load_x*(Macro.nely+1)+(Macro.nely+1-load_y);
F = sparse(2*loadnid(:), 1, -1, 2*(Macro.nelx+1)*(Macro.nely+1),1);
U = zeros(Macro.ndof,1);
[fixed_x, fixed_y] = meshgrid(0, 0:Macro.nely);
fixednid  = fixed_x*(Macro.nely+1)+(Macro.nely+1-fixed_y);
fixeddofs = [2*fixednid(:); 2*fixednid(:)-1];
freedofs  = setdiff(1:Macro.ndof,fixeddofs);
nodenrs = reshape(1:(Macro.nely+1)*(Macro.nelx+1),1+Macro.nely,1+Macro.nelx);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1,Macro.nele,1);
edofMat = repmat(edofVec,1,8)+repmat([0 1 2*Macro.nely+[2 3 0 1] -2 -1],Macro.nele,1);
iK = reshape(kron(edofMat,ones(8,1))',64*Macro.nele,1);
jK = reshape(kron(edofMat,ones(1,8))',64*Macro.nele,1);
% PREPARE FILTER
[Macro.H,Macro.Hs] = filtering2d(Macro.nelx, Macro.nely, Macro.nele, rmin);
[Micro.H,Micro.Hs] = filtering2d(Micro.nelx, Micro.nely, Micro.nele, 2);
% INITIALIZE ITERATION
Macro.x = zeros(Macro.nely,Macro.nelx);
Micro.x = zeros(Micro.nely,Micro.nelx);
for i = 1:Micro.nelx
    for j = 1:Micro.nely
        if sqrt((i-Micro.nelx/2-0.5)^2+(j-Micro.nely/2-0.5)^2) >= min(Micro.nelx,Micro.nely)/3
            Micro.x(j,i) = 1;
        end
    end
end
% for i = 1:Micro.nelx
%     for j = 1:Micro.nely
%         if (i+j>=7/8*Micro.nely && i+j<=9/8*Micro.nely) || (i-j>=-1/8*Micro.nely && i-j<=1/8*Micro.nely)
%             Micro.x(j,i) = 1;
%         end
%     end
% end
loop = 0; change=1;

lambda = nu*E0/(1+nu)/(1-2*nu);
mu = E0/2/(1+nu);    lambda = 2*lambda*mu/(lambda+2*mu);
CH = lambda*[1 1 0; 1 1 0; 0 0 0]+mu*[2 0 0; 0 2 0; 0 0 1];
[KE] = elementMatVec2D(Macro.Elex/2, Macro.Eley/2, CH); % 实体单元刚度

% parent_dir_name =strcat('Experiment_results_',num2str(Macro.nelx),'x',num2str(Macro.nely),'_', num2str(Macro.Vol),'_', num2str(Micro.nelx),'x',num2str(Micro.nely),'_', num2str(Micro.Vol),'\');
% mkdir(parent_dir_name);

while change>0.001 
    loop = loop+1;
    vol = max(vol*(1-er),Macro.Vol);
    vmi=mean(Micro.x(:));
    x_core = 0.5*ones(Macro.nely,Macro.nelx);%-Macro.x;
    x_sandwich=Macro.x+x_core*vmi;
    if loop >1; olddc = Macro.dc; end
    % FE-ANALYSIS AT TWO SCALES
    [DH, dDH] = EBHM2D(Micro.x, Micro.length, Micro.width, E0, Emin, nu, penal);
    Ke = elementMatVec2D(Macro.Elex/2, Macro.Eley/2, DH);
    sK = reshape(KE(:)*Macro.x(:)',64*Macro.nele,1);
    sK_core = reshape(Ke(:)*x_core(:)',64*Macro.nele,1);
%     K = sparse(iK,jK,sK)+sparse(iK,jK,sK_core);
    K = sparse(iK,jK,sK_core);
    K = (K+K')/2;
    U(freedofs,:) = K(freedofs,freedofs)\F(freedofs,:);
    % OBJECTIVE FUNCTION AND SENSITIVITY ANALYSIS
    ce = reshape(sum((U(edofMat)*KE).*U(edofMat),2),Macro.nely,Macro.nelx);
    Macro.dc = -Macro.x.*ce;
    Macro.dv = ones(Macro.nely, Macro.nelx);
    Micro.dc = zeros(Micro.nely, Micro.nelx);
    for i = 1:Micro.nele
        dDHe = [dDH{1,1}(i) dDH{1,2}(i) dDH{1,3}(i);
                dDH{2,1}(i) dDH{2,2}(i) dDH{2,3}(i);
                dDH{3,1}(i) dDH{3,2}(i) dDH{3,3}(i)];
        [dKE] = elementMatVec2D(Macro.Elex, Macro.Eley, dDHe);
        dce = reshape(sum((U(edofMat)*dKE).*U(edofMat),2),Macro.nely,Macro.nelx);
        Micro.dc(i) = -sum(sum((Emin+x_core*(1-Emin)).*dce));
    end
    Micro.dv = ones(Micro.nely, Micro.nelx);
    % FILTERING AND MODIFICATION OF SENSITIVITIES
    Macro.dc(:) = Macro.H*Macro.dc(:)./Macro.Hs; Macro.dv(:) = Macro.H*Macro.dv(:)./Macro.Hs;
    Micro.dc(:) = Micro.H*Micro.dc(:)./Micro.Hs; Micro.dv(:) = Micro.H*Micro.dv(:)./Micro.Hs;
%     Macro.dc(:) = Macro.H*(Macro.dc(:).*Macro.x(:)./Macro.Hs); Macro.dv(:) = Macro.H*(Macro.dv(:).*Macro.x(:)./Macro.Hs);
%     Micro.dc(:) = Micro.H*(Micro.dc(:).*Micro.x(:)./Micro.Hs); Micro.dv(:) = Micro.H*(Micro.dv(:).*Micro.x(:)./Micro.Hs);

    % SENSITIVITY LAYERING 
    dc_layered = repmat(mean(Macro.dc,2),1,Macro.nelx);
    dv_layered = repmat(mean(Macro.dv,2),1,Macro.nelx);

    ce_core = reshape(sum((U(edofMat)*Ke).*U(edofMat),2),Macro.nely,Macro.nelx);
    c(loop) = sum(sum((Emin+x_core.*(1-Emin)).*ce_core))+sum(sum(Macro.x.*ce));
    % OPTIMALITY CRITERIA UPDATE MACRO AND MICRO ELELMENT DENSITIES
%     [Macro.x, Macro.x, Macro.change] = OC(x_layered, dc_layered, dv_layered, Macro.H, Macro.Hs, Macro.Vol, Macro.nele, loop);
    if loop > 1; Macro.dc = (Macro.dc+olddc)/2.;  end
%     Macro.x = ADDDLE(Macro.nely,Macro.nelx,Macro.dc,Macro.dv,vmi,vol);
    [Micro.x, Micro.change] = OC(Micro.x, Micro.dc, Micro.dv, Micro.H, Micro.Hs, Micro.Vol, Micro.nele, loop);
    Macro.x = reshape(Macro.x, Macro.nely, Macro.nelx); Micro.x = reshape(Micro.x, Micro.nely, Micro.nelx);
    % PRINT RESULTS
    if loop > 10
        change = abs(sum(c(loop-9:loop-5))-sum(c(loop-4:loop)))/sum(c(loop-4:loop));
    end
    fprintf(' It.:%5i Obj.:%11.4f Macro_Vol.:%7.3f Micro_Vol.:%7.3f Change.:%7.3f\n',...
             loop,c(loop),mean(x_sandwich(:)),mean(Micro.x(:)), change);
%     h1=figure(1);clf;colormap(gray); imagesc(1-x_sandwich); clim([0 1]); axis equal; axis off; drawnow;
    h2=figure(2);clf;colormap(gray); imagesc(1-Micro.x); clim([0 1]); axis equal; axis off; drawnow;
     %% VISUALIZE AND SAVE RESULTS
%     FileName = [parent_dir_name,'\Macro_',int2str(loop),'_','.jpg'];
%     saveas(h1,FileName);
%     
%     FileName = [parent_dir_name,'\Micro_',int2str(loop),'_','.jpg'];
%     saveas(h2,FileName);
% 
%     FileName=[parent_dir_name,'\DH.txt'];
%     save(FileName, 'DH','-ascii');
    
end
end
%% SUB FUNCTION:filtering2D
function [H,Hs] = filtering2d(nelx, nely, nele, rmin)
iH = ones(nele*(2*(ceil(rmin)-1)+1)^2,1);
jH = ones(size(iH));
sH = zeros(size(iH));
k = 0;
for i1 = 1:nelx
    for j1 = 1:nely
        e1 = (i1-1)*nely+j1;
        for i2 = max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nelx)
            for j2 = max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),nely)
                e2 = (i2-1)*nely+j2;
                k = k+1;
                iH(k) = e1;
                jH(k) = e2;
                sH(k) = max(0,rmin-sqrt((i1-i2)^2+(j1-j2)^2));
            end
        end
    end
end
% index=0.;
% for i1 = 1:nelx
%     for j1 = 1:nely
%         e1 = (i1-1)*nely+j1;
%         [i2,j2] = ndgrid(max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nelx),max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),nely));
%         e2 = (i2(:)-1)*nely+j2(:);
%         iH(index + (1:numel(e2))) = e1;
%         jH(index + (1:numel(e2))) = e2;
%         sH(index + (1:numel(e2))) = max(0,rmin-sqrt((i1-i2(:)).^2+(j1-j2(:)).^2));
%         index = index + numel(e2);
%     end
% end
H = sparse(iH,jH,sH); Hs = sum(H,2);
end
%% SUB FUNCTION: EBHM2D
function [DH, dDH] = EBHM2D(den, lx, ly, E0, Emin, nu, penal)
% the initial definitions of the PUC  
D0=E0/(1-nu^2)*[1 nu 0; nu 1 0; 0 0 (1-nu)/2];  % the elastic tensor
[nely, nelx] = size(den);
nele = nelx*nely;
dx = lx/nelx; dy = ly/nely;
Ke = elementMatVec2D(dx/2, dy/2, D0);
Num_node = (1+nely)*(1+nelx);
nodenrs = reshape(1:Num_node,1+nely,1+nelx);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1,nele,1);
edofMat = repmat(edofVec,1,8)+repmat([0 1 2*nely+[2 3 0 1] -2 -1],nele,1);
% 3D periodic boundary formulation
alldofs = (1:2*(nely+1)*(nelx+1));
n1 = [nodenrs(end,[1,end]),nodenrs(1,[end,1])];
d1 = reshape([(2*n1-1);2*n1],1,8);
n3 = [nodenrs(2:end-1,1)',nodenrs(end,2:end-1)];
d3 = reshape([(2*n3-1);2*n3],1,2*(nelx+nely-2));
n4 = [nodenrs(2:end-1,end)',nodenrs(1,2:end-1)];
d4 = reshape([(2*n4-1);2*n4],1,2*(nelx+nely-2));
d2 = setdiff(alldofs,[d1,d3,d4]);
e0 = eye(3);
ufixed = zeros(8,3);
for j = 1:3
    ufixed(3:4,j) = [e0(1,j),e0(3,j)/2;e0(3,j)/2,e0(2,j)]*[lx;0];
    ufixed(7:8,j) = [e0(1,j),e0(3,j)/2;e0(3,j)/2,e0(2,j)]*[0;ly];
    ufixed(5:6,j) = ufixed(3:4,j)+ufixed(7:8,j);
end
wfixed = [repmat(ufixed(3:4,:),nely-1,1);repmat(ufixed(7:8,:),nelx-1,1)];
% the reduced elastic equilibrium equation to compute the induced displacement field
iK = reshape(kron(edofMat,ones(8,1))',64*nelx*nely,1);
jK = reshape(kron(edofMat,ones(1,8))',64*nelx*nely,1);
sK = reshape(Ke(:)*(Emin+den(:)'.^penal*(1-Emin)),64*nelx*nely,1);
K  = sparse(iK,jK,sK); K = (K + K')/2;
Kr = [K(d2,d2),K(d2,d3)+K(d2,d4);K(d3,d2)+K(d4,d2),K(d3,d3)+K(d4,d3)+K(d3,d4)+K(d4,d4)];
U(d1,:)= ufixed;
U([d2,d3],:) = Kr\(-[K(d2,d1);K(d3,d1)+K(d4,d1)]*ufixed-[K(d2,d4);K(d3,d4)+K(d4,d4)]*wfixed);
U(d4,:) = U(d3,:) + wfixed;
% homogenization to evaluate macroscopic effective properties
DH = zeros(3); qe = cell(3,3); dDH = cell(3,3);
cellVolume = lx*ly;
for i = 1:3
    for j = 1:3
        U1 = U(:,i); U2 = U(:,j);
        qe{i,j} = reshape(sum((U1(edofMat)*Ke).*U2(edofMat),2),nely,nelx)/cellVolume;
        DH(i,j) = sum(sum((Emin+den.^penal*(1-Emin)).*qe{i,j}));
        dDH{i,j} = penal*(1-Emin)*den.^(penal-1).*qe{i,j};
    end
end
% disp('--- Homogenized elasticity tensor ---'); disp(DH)
end
%% SUB FUNCTION: elementMatVec2D
function Ke = elementMatVec2D(a, b, DH)
GaussNodes = [-1/sqrt(3); 1/sqrt(3)]; GaussWeigh = [1 1];
L = [1 0 0 0; 0 0 0 1; 0 1 1 0];
Ke = zeros(8,8);
for i = 1:2
    for j = 1:2
        GN_x = GaussNodes(i); GN_y = GaussNodes(j);
        dN_x = 1/4*[-(1-GN_x)  (1-GN_x) (1+GN_x) -(1+GN_x)];
        dN_y = 1/4*[-(1-GN_y) -(1+GN_y) (1+GN_y)  (1-GN_y)];
        J = [dN_x; dN_y]*[ -a  a  a  -a;  -b  -b  b  b]';
        G = [inv(J) zeros(size(J)); zeros(size(J)) inv(J)];
        dN(1,1:2:8) = dN_x; dN(2,1:2:8) = dN_y;
        dN(3,2:2:8) = dN_x; dN(4,2:2:8) = dN_y;
        Be = L*G*dN;
        Ke = Ke + GaussWeigh(i)*GaussWeigh(j)*det(J)*Be'*DH*Be;
    end
end
end
%% SUB FUNCTION: OC
function [x, change] = OC(x, dc, dv, H, Hs, volfrac, nele, loop)
% if loop<20, move=0.2; else, move=0.05; end
move = 0.05;
l1 = 0; l2 = 1e6;
while (l2-l1)/(l1+l2) > 1e-4
    lmid = 0.5*(l2+l1);
    xnew = max(0.001,max(x-move,min(1,min(x+move,x.*sqrt(-dc./dv/lmid)))));
    x(:) = (H*xnew(:))./Hs; 
    if sum(x(:)) > volfrac*nele, l1 = lmid; else, l2 = lmid; end
end
change = max(abs(xnew(:)-x(:))); 
x = xnew;
end
%% SUBFUNCTION
function [x] = ADDDLE(nely,nelx,dc,dv,vmi,vol)
    l1 = min(min(-dc./dv)); l2 = max(max(-dc./dv));
    while ((l2-l1)/l2 > 1e-9)
        th = (l1+l2)/2;
        x = max(1e-9,sign(-dc./dv-th));
        if sum(sum(x))+(nely*nelx-sum(x(:)))*vmi-vol*(nelx*nely) > 0
            l1 = th;
        else
            l2 = th;
        end
    end
end
%======================================================================================================================%
% Function ConTop2D:                                                                                                   %
% A compact and efficient MATLAB code for Concurrent topology optimization of multiscale composite structures          %
% in Matlab.                                                                                                           %
%                                                                                                                      %
% Developed by: Jie Gao, Zhen Luo, Liang Xia and Liang Gao*                                                            %
% Email: gaoliang@mail.hust.edu.cn (GabrielJie_Tian@163.com)                                                           %
%                                                                                                                      %
% Main references:                                                                                                     %
%                                                                                                                      %
% (1) Jie Gao, Zhen Luo, Liang Xia, Liang Gao. Concurrent topology optimization of multiscale composite structures     %
% in Matlab. Accepted in Structural and multidisciplinary optimization.                                                %
%                                                                                                                      %
% (2) Xia L, Breitkopf P. Design of materials using topology optimization and energy-based homogenization approach in  %
% Matlab. % Structural and multidisciplinary optimization, 2015, 52(6): 1229-1241.                                     %
%                                                                                                                      %
% *********************************************   Disclaimer   ******************************************************* %
% The authors reserve all rights for the programs. The programs may be distributed and used for academic and           %
% educational purposes. The authors do not guarantee that the code is free from errors,and they shall not be liable    %
% in any event caused by the use of the program.                                                                       %
%======================================================================================================================%