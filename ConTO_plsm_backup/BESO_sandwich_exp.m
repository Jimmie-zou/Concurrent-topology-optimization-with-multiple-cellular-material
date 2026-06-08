function BESO_sandwich %(nx,ny,vol_con,er,rmin)
scale = 1;
nx = 80*scale; ny = 50*scale;
nelx = 40; nely = 40;
E0 = 1; nu = 0.3; vol_con = 0.6;
er = 0.03; rmin = 5*scale^1.5; vmi=0.4520;
%% INITIALIZE PATTERN
x = ones(ny,nx); vol = 1; iter = 0; change = 1; c = [];
%% INDEXING NODES AND ELEMENT
nodenrs = reshape(1:(1+nx)*(1+ny),1+ny,1+nx);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1,nx*ny,1);
edofMat = repmat(edofVec,1,8)+repmat([0 1 2*ny+[2 3 0 1] -2 -1],nx*ny,1);
%% STIFFNESS MATRIX
lambda = nu*E0/(1+nu)/(1-2*nu);
mu = E0/2/(1+nu);    lambda = 2*lambda*mu/(lambda+2*mu);
C = lambda*[1 1 0; 1 1 0; 0 0 0]+mu*[2 0 0; 0 2 0; 0 0 1];
[KE] = elementMatVec2D(1, 1, C); % 实体单元刚度
Ke=[0.0943594247452010	0.0651570298574266	-0.0329903864375533	0.00378799154978452	-0.0471797123725989	-0.0651570298574323	-0.0141893259350489	-0.00378799154977889;
0.0651570298574364	0.0943594247451847	-0.00378799154978972	-0.0141893259350588	-0.0651570298574389	-0.0471797123725879	0.00378799154979224	-0.0329903864375380;
-0.0329903864375484	-0.00378799154978436	0.0943594247452075	-0.0651570298574492	-0.0141893259350538	0.00378799154978999	-0.0471797123726054	0.0651570298574435;
0.00378799154978632	-0.0141893259350544	-0.0651570298574465	0.0943594247452027	-0.00378799154978380	-0.0329903864375425	0.0651570298574440	-0.0471797123726058;
-0.0471797123725989	-0.0651570298574323	-0.0141893259350489	-0.00378799154977889	0.0943594247452010	0.0651570298574266	-0.0329903864375533	0.00378799154978452;
-0.0651570298574390	-0.0471797123725879	0.00378799154979224	-0.0329903864375380	0.0651570298574364	0.0943594247451848	-0.00378799154978972	-0.0141893259350588;
-0.0141893259350538	0.00378799154979000	-0.0471797123726054	0.0651570298574435	-0.0329903864375484	-0.00378799154978436	0.0943594247452076	-0.0651570298574492;
-0.00378799154978380	-0.0329903864375425	0.0651570298574440	-0.0471797123726058	0.00378799154978632	-0.0141893259350544	-0.0651570298574465	0.0943594247452027];
iK = reshape(kron(edofMat,ones(8,1))',64*nx*ny,1);
jK = reshape(kron(edofMat,ones(1,8))',64*nx*ny,1);
%% DEFINE LOADS AND SUPPORTS (CANTILEVER)
F = sparse(2*(nx+1)*(ny+1),1,-1,2*(ny+1)*(nx+1),1);
U = zeros(2*(ny+1)*(nx+1),1);
fixeddofs = 1:2*(ny+1);
alldofs = 1:2*(ny+1)*(nx+1);
freedofs = setdiff(alldofs,fixeddofs);
%% PREPARE FILTER
[H,Hs]=filter(nx,ny,rmin);
% r_x = 100; r_y = 1.;
% [dy, dx] = meshgrid(-ceil(r_x):ceil(r_x), -ceil(r_y):ceil(r_y));
% h_kernel = max(0, 1 - sqrt((dx/r_x).^2 + (dy/r_y).^2));
% h_kernel = h_kernel / sum(h_kernel(:)); % 归一化  
%% MAIN OPTIMIZATION LOOP
while change > 0.0001 || vol>vol_con
    iter = iter + 1;
    vol = max(vol*(1-er),vol_con);
    if iter >1; olddc = dc; end
    % layering
%     x_face = reshape((x==1),ny,nx);
    x_face = x;
    x_core = 1-x_face;
    x_sandwich=x+x_core*vmi;
   
    % FINITE ELEMENT ANALYSIS
    sK_core = reshape(Ke(:)*E0*x_core(:)',64*nx*ny,1);
    K_core = sparse(iK,jK,sK_core);
    sK_face = reshape(KE(:)*E0*x_face(:)',64*nx*ny,1);
    K_face = sparse(iK,jK,sK_face);  K=K_face+K_core;
    K = (K+K')/2;
    U(freedofs) = decomposition(K(freedofs,freedofs),'chol','lower')\F(freedofs);  
    ce = reshape(sum((U(edofMat)*(KE-Ke)).*U(edofMat),2),ny,nx);
    ce_face = reshape(sum((U(edofMat)*KE).*U(edofMat),2),ny,nx);
    ce_core = reshape(sum((U(edofMat)*Ke).*U(edofMat),2),ny,nx);
    c(iter) = sum(sum(x_face.*ce_face))+sum(sum(x_core.*ce_core));
%     c = [c, 0.5.*sum(sum(x_sandwich*E0.*ce))];
    % SENSITIVITY ANALYSIS
    dc = -x_face.*ce;
    dv = ones(ny,nx);
    dc(:) = H*dc(:)./Hs;
    % 2. 对灵敏度场进行卷积平滑
%     dc = conv2(dc, h_kernel, 'same');
%     dv = conv2(dv, h_kernel, 'same'); % dv 通常是全1矩阵，卷积后处理边界效应

    if iter > 1; dc = (dc+olddc)/2.; end  % STABILIZATION OF EVOLUTIONARY PROCESS
    dc_layered = repmat(mean(dc,2),1,nx);
    dv_layered = repmat(mean(dv,2),1,nx);
    % BESO DESIGN UPDATE
    x=ADDDLE(ny,nx,dc,dv,vmi,vol);
    % PRINT RESULTS AND PLOT DENSITIES
    if iter > 10
        change = abs(sum(c(iter-9:iter-5))-sum(c(iter-4:iter)))/sum(c(iter-4:iter));
    end
    disp([' It.: ' sprintf('%2i',iter) ' Obj.: ' sprintf('%6.4f',c(iter)) ' Vol.: ' sprintf('%5.3f',sum(sum(x_sandwich))/(nx*ny)) ' ch.: ' sprintf('%5.3f',change)])
    clf; colormap(gray); imagesc(1-x_sandwich); clim([0 1]);axis equal tight off; pause(1e-6);
end
end
%%

%% element stiffness matrix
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
%% PREPARE FILTER
function [H,Hs]=filter(nelx,nely,rmin)
iH = ones(nelx*nely*(2*(ceil(rmin)-1)+1)^2,1);
jH = ones(size(iH));  sH = zeros(size(iH));
index=0.;
for i1 = 1:nelx
    for j1 = 1:nely
        e1 = (i1-1)*nely+j1;
        [i2,j2] = ndgrid(max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nelx),max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),nely));
        e2 = (i2(:)-1)*nely+j2(:);
        iH(index + (1:numel(e2))) = e1;
        jH(index + (1:numel(e2))) = e2;
        sH(index + (1:numel(e2))) = max(0,rmin-sqrt((i1-i2(:)).^2+(j1-j2(:)).^2));
        index = index + numel(e2);
    end
end
H = sparse(iH,jH,sH); Hs = sum(H,2);
end
%% UPDATING
function [x] = ADDDLE(nely,nelx,dc,dv,vmi,vol)
    l1 = min(min(-dc./dv)); l2 = max(max(-dc./dv));
    while ((l2-l1)/l2 > 1e-9)
        th = (l1+l2)/2;
        x = max(0,sign(-dc./dv-th));
        if sum(sum(x))+(nely*nelx-sum(x(:)))*vmi-vol*(nelx*nely) > 0
            l1 = th;
        else
            l2 = th;
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This Matlab code was written by Zicheng Zhuang and Yi Min Xie            %
% The Centre for Innovative Structures and Materials (CISM),               %
% RMIT University, Melbourne, VIC, Australia                               %
% Please send your comments to: zhuanginhongkong@outlook.com               %
%                                                                          %
% This code is proposed for educational purposes.                          %
%                                                                          %
% Disclaimer:                                                              %
% The authors reserve all rights but do not guarantee that the code is     %
% free from errors. Furthermore, we shall not be liable in any event.      %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%