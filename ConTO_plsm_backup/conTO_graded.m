%%%% AN 88 LINE TOPOLOGY OPTIMIZATION CODE Nov, 2010 %%%%
function conTO_graded
%% MATERIAL PROPERTIES
nx = 120; ny=40; volfrac = 0.5;
nelx = 40; nely = 40;
penal = 1; rmin= 2.5; ft = 1;
EW=1; EH=1; cIMQ=1/(EW*EH/nelx/nely);
DomainSize = [EW EH];
EleNumPerRow=nelx;  EleNumPerCol=nely;
E0 = 10; nu = 0.3; 
vol_ma = 0.6; 
nCluster=5;
%% PREPARE FINITE ELEMENT ANALYSIS
nodenrs = reshape(1:(1+nx)*(1+ny),1+ny,1+nx);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1,nx*ny,1);
edofMat = repmat(edofVec,1,8)+repmat([0 1 2*ny+[2 3 0 1] -2 -1],nx*ny,1);
iK = reshape(kron(edofMat,ones(8,1))',64*nx*ny,1);
jK = reshape(kron(edofMat,ones(1,8))',64*nx*ny,1);
% DEFINE LOADS AND SUPPORTS 
% F = sparse(2,1,-1e4,2*(ny+1)*(nx+1),1);
% fixeddofs = union([1:2:2*(ny+1)],[2*(nx+1)*(ny+1)]);
F = sparse(2*(ny+1)*(nx)+ny+2,1,-5,2*(ny+1)*(nx+1),1);
% F = sparse(2*(ny+1)*(nx+1),1,-5,2*(ny+1)*(nx+1),1);
fixeddofs = 1:2*(ny+1);
U = zeros(2*(ny+1)*(nx+1),1);
alldofs = 1:2*(ny+1)*(nx+1);
freedofs = setdiff(alldofs,fixeddofs);
%% PREPARE FILTER
iH = ones(nx*ny*(2*(ceil(rmin)-1)+1)^2,1);
jH = ones(size(iH));  sH = zeros(size(iH));
index=0.;
for i1 = 1:nx
    for j1 = 1:ny
        e1 = (i1-1)*ny+j1;
        [i2,j2] = ndgrid(max(i1-(ceil(rmin)-1),1):min(i1+(ceil(rmin)-1),nx),max(j1-(ceil(rmin)-1),1):min(j1+(ceil(rmin)-1),ny));
        e2 = (i2(:)-1)*ny+j2(:);
        iH(index + (1:numel(e2))) = e1;
        jH(index + (1:numel(e2))) = e2;
        sH(index + (1:numel(e2))) = max(0,rmin-sqrt((i1-i2(:)).^2+(j1-j2(:)).^2));
        index = index + numel(e2);
    end
end
H = sparse(iH,jH,sH); Hs = sum(H,2);
%%
color=[255 255 255;     0 0 239;     0 0 255;     0 16 255;    0 32 255;   0 48 255;   0 64 255;   0 80 255;    0 96 255;  
       0 111 255;   0 128 255;   0 143 255;   0 159 255;   0 175 255;  0 191 255;  0 207 255;  0 223 255;   0 239 255;   
       0 255 255;   16 255 239;  32 255 223;  48 255 207;  64 255 191; 80 255 175; 96 255 159; 111 255 143; 128 255 128; 
       143 255 111; 159 255 96;  175 255 80;  191 255 64;  207 255 48; 223 255 32; 239 255 16; 255 239 0;   255 223 0;   
       255 207 0;   255 191 0;   255 175 0;   255 159 0;   255 143 0;  255 128 0;  255 111 0;  255 96 0;    255 80 0;   
       255 64 0;    255 48 0;    255 32 0;    255 16 0;    255 0 0;    239 0 0;    223 0 0;    207 0 0;     191 0 0;]./255;
%% INITIALIZE ITERATION
x = repmat(volfrac,ny,nx);
xPhys = x;
iter = 0; change = 1;
% micro
HoleRadius = 9;
passive = zeros(nely+1,nelx+1);
% passive(nely/4+1:nely/4+2  ,1:2) = 1;  passive(nely/4+1:nely/4+2,   end-1:end) = 1;
% passive(3*nely/4:3*nely/4+1,1:2) = 1;  passive(3*nely/4:3*nely/4+1,end-1:end) = 1;
passive(1:2,1:2) = 1;  passive(1:2,end-1:end) = 1;
passive(end-1:end,1:2) = 1;  passive(end-1:end,end-1:end) = 1;
aspect = DomainSize(2)/EleNumPerCol;

[Phi0, RBFGridXYi, FEANodeXYi] = IniDesign_New2(nelx, nely, DomainSize, HoleRadius);
NodeXYi = FEANodeXYi;  % all element nodes' coordinates: n-by-2 dimension
CentXYi = RBFGridXYi;    % all RBF knots' coordinates: n-by-2 dimension
[A] = CollecMatrix_IMQ(NodeXYi, CentXYi, cIMQ, DomainSize, nelx, nely);
% save PLSM A
% load('PLSM.mat', 'A')
Phi0 = reshape(Phi0,nely+1,nelx+1); Phi0(find(passive)) = 1/3*max(max(Phi0));
Phi0 = reshape(Phi0,(nely+1)*(nelx+1),1);
Phi = repmat(Phi0,1,nCluster); 
f1 = Phi0;                 % the initial value "f" over knotes : (nely+1)*(nelx+1)-by-1
[R1,R2] = dwt(f1,'db1');
fx=[R1;R2]; Bx = A\fx; 
coef = idwt(Bx(1:length(R1)),Bx((length(R1)+1):end),'db1');
coeff1 = coef(1:(nelx+1)*(nely+1));
Coef= repmat(coeff1,1,nCluster);

dCH11_all = zeros((nely+1)*(nelx+1), nCluster);
dCH12_all = zeros((nely+1)*(nelx+1), nCluster);
dCH13_all = zeros((nely+1)*(nelx+1), nCluster);
dCH22_all = zeros((nely+1)*(nelx+1), nCluster);
dCH23_all = zeros((nely+1)*(nelx+1), nCluster);
dCH33_all = zeros((nely+1)*(nelx+1), nCluster);
%% make dir
str1 = strcat('Micro_Results_',num2str(EleNumPerRow),'x',num2str(EleNumPerCol));
parent_dir_name =strcat('Experiment_results_', num2str(vol_ma),'\');
Micro_result_dir = strcat(parent_dir_name,str1);
mkdir(Micro_result_dir);
str2 = strcat('Macrostructure',num2str(nx),'x',num2str(ny),'_v',num2str(vol_ma));
Macro_results_dir = strcat(parent_dir_name,str2);
mkdir(Macro_results_dir);
[x_discret, x_idx, vol_mi] = cluster_density_improved(xPhys, nCluster);
%% START ITERATION
dc_old = zeros(ny, nx);
while change > 0.01 && iter < 200
  iter = iter + 1;
  %% homogenization and FE assembly with cluster-weighted stiffness
  sK = zeros(64, ny*nx);
  Ke_all = zeros(8, 8, nCluster);
  A0_all = zeros(nCluster, 1);
  CH_all = zeros(9, nCluster);
  for nc = 1:nCluster
    [dCH11_all(:,nc),dCH12_all(:,nc),dCH13_all(:,nc),dCH22_all(:,nc),dCH23_all(:,nc),dCH33_all(:,nc),Ke_nc, ...
        A0_all(nc),CH_all(:,nc)] = FEACalculation_CM(Phi(:,nc),nelx,nely,EW,EH,EW,EH,E0,nu);
    Ke_all(:,:,nc) = Ke_nc;
    sK = sK + Ke_nc(:) * max(x_idx(:,nc), 1e-3)'.^penal;
  end
  %% FE-ANALYSIS
  K = sparse(iK, jK, sK(:)); K = (K+K')/2;
  U(freedofs) = K(freedofs, freedofs) \ F(freedofs);
  %% OBJECTIVE FUNCTION AND SENSITIVITY ANALYSIS
  ce = zeros(ny*nx, 1);
  for nc = 1:nCluster
    ce = ce + x_idx(:,nc).*sum((U(edofMat)*Ke_all(:,:,nc)).*U(edofMat),2);
  end
  ce = reshape(ce, ny, nx);
  c = sum(ce(:));
  dc = -ce./max(xPhys,1e-3);
  dv = ones(ny, nx);
  %% FILTERING/MODIFICATION OF SENSITIVITIES
  if ft == 1
    dc(:) = H*(x(:).*dc(:))./Hs./max(1e-3,x(:));
  elseif ft == 2
    dc(:) = H*(dc(:)./Hs);
    dv(:) = H*(dv(:)./Hs);
  end
  %% sensitivity damping with history
  if iter > 2; dc = 0.3*dc+0.7*dc_old; end
  dc_old = dc;
  %% Macro scale update
  [x, xPhys, change] = OC(x, dc, dv, nx, ny, vol_ma, ft);
  [x_discret, x_idx, vol_mi] = cluster_density_improved(xPhys, nCluster);
  %% Micro update
  for nc = 1:length(vol_mi)
      if vol_mi(nc) > 1e-3
      [~,Phi_nc,Coef_nc] = TopMMALSM(EleNumPerRow, EleNumPerCol, CentXYi, iter, DomainSize, vol_mi(nc), passive, nelx, nely, Coef(:,nc), ...
          Phi(:,nc), A, rmin, aspect, cIMQ, A0_all(nc), Ke_all(:,:,nc),U, nx, ny, dCH11_all(:,nc), dCH12_all(:,nc), dCH13_all(:,nc), ...
          dCH22_all(:,nc), dCH23_all(:,nc), dCH33_all(:,nc), EW, EH, CH_all(:,nc), edofMat, x_idx(:,nc), Micro_result_dir,nc);
      Phi(:,nc) = Phi_nc;
      Coef(:,nc) = Coef_nc;
      else
      Phi(:,nc) = -ones((nely+1)*(nelx+1),1);
      end
  end
  %% PRINT RESULTS
  fprintf(' It.:%5i Obj.:%11.4f Vol.:%7.3f ch.:%7.3f\n', iter, c, mean(x_discret(:)), change);
  %% PLOT DENSITIES
  figure(11); colormap(color); imagesc(x_discret); clim([0 1]); axis equal off; drawnow;
end
end
%% OC update
function [x,xPhys,change] = OC(x,dc,dv,nx,ny,volfrac,ft)
l1 = 0; l2 = 1e9; move = 0.1;
  while (l2-l1)/(l1+l2) > 1e-3
    lmid = 0.5*(l2+l1);
    xnew = max(0,max(x-move,min(1,min(x+move,x.*sqrt(max(1e-10,-dc./dv/lmid))))));
    if ft == 1
      xPhys = xnew;
    elseif ft == 2
      xPhys(:) = (H*xnew(:))./Hs;
    end
    if sum(xPhys(:)) > volfrac*nx*ny, l1 = lmid; else; l2 = lmid; end
  end
  change = max(abs(xnew(:)-x(:)));
  x = xnew;
end
%%
function [rho_discrete,x_idx,center] = cluster(xPhys, nCluster)
rho = xPhys(:);
N = numel(rho);

[rho_sort,idx] = sort(rho);
group = ceil((1:N)'*nCluster/N);
center = accumarray(group,rho_sort,[],@mean);

rho_discrete = zeros(N,1);
rho_discrete(idx) = center(group);
rho_discrete = reshape(rho_discrete,size(xPhys));

x_idx = sparse((1:N)',group,1,N,nCluster);
x_idx(idx,:) = x_idx; % 储存每一类的坐标
end
