function TopOpt_PLSM2D(nelx,nely,volfrac)

 nelx=100; nely=50; volfrac=0.4;

%% DESCRIPTIONS
%=================================================================================================================%
% A matlab code for 2D topology optimization using parametric level set method (PLSM).                            %
%                                                                                                                 %
% developed by: Jie Gao                                                                                           %
% Email: GabrielJie_Tian@163.com                                                                                  %
% Wechat: 18162317728                                                                                             %
%                                                                                                                 %
% A simple numerical example for cantilever beam with unsymmetric loads and boundary conditions                   %
% Matlab code: TopOpt_PLSM2D(100,50,0.3)                                                                          %
%=================================================================================================================%
%% Material properties
E0 = 1; Emin = 1e-9; nu = 0.3;
%% Prepare finite element analysis
A11 = [12  3 -6 -3;  3 12  3  0; -6  3 12 -3; -3  0 -3 12];
A12 = [-6 -3  0  3; -3 -6 -3 -6;  0 -3 -6  3;  3 -6  3 -6];
B11 = [-4  3 -2  9;  3 -4 -9  4; -2 -9 -4 -3;  9  4 -3 -4];
B12 = [ 2 -3  4 -9; -3  2  9 -2;  4  9  2  3; -9 -2  3  2];
KE = 1/(1-nu^2)/24*([A11 A12;A12' A11]+nu*[B11 B12;B12' B11]);
eleN1 = repmat((2:nely+1)',1,nelx)+kron(0:nelx-1,(nely+1)*ones(nely,1));
eleNode = repmat(eleN1(:),1,4)+repmat([0,nely+[1,0],-1],nelx*nely,1);
edofMat = kron(eleNode,[2,2])+repmat([-1,0],nelx*nely,4);
iK = reshape(kron(edofMat,ones(8,1))',64*nelx*nely,1);
jK = reshape(kron(edofMat,ones(1,8))',64*nelx*nely,1);
%% Initial level set function and Radial basis function
r = nely*0.1; %RADIUS OF INITIAL HOLES
hole_X = nelx*[repmat([1/6,5/6],1,3),repmat([0,1/3,2/3,1],1,2),1/2];
hole_Y = nely*[kron([0,1/2,1],ones(1,2)),kron([1/4,3/4],ones(1,4)),1/2];
[Node_X,Node_Y] = meshgrid(0:1:nelx,0:1:nely);
dX = bsxfun(@minus,Node_X(:),hole_X);
dY = bsxfun(@minus,Node_Y(:),hole_Y);
Phi = reshape(min(sqrt(dX.^2+dY.^2)-r, [], 2), nely+1, nelx+1);
%% Define radial basis functions
Rx = bsxfun(@minus,Node_X(:),Node_X(:)');
Ry = bsxfun(@minus,Node_Y(:),Node_Y(:)');
dmi = 2.5; cRBF = 1e-4;
R = sqrt(Rx.^2+Ry.^2+cRBF^2)/dmi;
G = (max(0,1-R).^4).*(4*R+1);
pGpX = (max(0,1-R).^3).*(-20*R).*(Rx./R/dmi^2);
pGpY = (max(0,1-R).^3).*(-20*R).*(Ry./R/dmi^2);
Alpha = G\Phi(:);
%% Boundary conditions and load locations
[load_x, load_y] = meshgrid(nelx, nely/2);
loadnid  = load_x*(nely+1)+(nely+1-load_y);
loaddofs = 2*loadnid(:);
F = sparse(loaddofs, 1, -1, 2*(nelx+1)*(nely+1),1);
[fixed_x, fixed_y] = meshgrid(0, 0:nely);
fixednid  = fixed_x*(nely+1)+(nely+1-fixed_y);
fixeddofs = [2*fixednid(:); 2*fixednid(:)-1];
alldofs   = 1:2*(nelx+1)*(nely+1);
freedofs  = setdiff(alldofs,fixeddofs);
U = zeros(2*(nely+1)*(nelx+1),1);
%% ITERATION OPTIMIZATION
nLoop = 200; nRelax = 50;
comp = zeros(nLoop,1); vol = zeros(nLoop,1);
xval = Alpha;
for loop = 1:nLoop
    %% FINITE ELEMENT ANALYSIS
    [s,t] = meshgrid(-1:0.1:1,-1:0.1:1);
    tmpPhi = (1-s(:)).*(1-t(:))/4*Phi(eleNode(:,1))'+(1+s(:)).*(1-t(:))/4*...
        Phi(eleNode(:,2))'+(1+s(:)).*(1+t(:))/4*Phi(eleNode(:,3))'+...
        (1-s(:)).*(1+t(:))/4*Phi(eleNode(:,4))';
    eleVol = sum(tmpPhi>=0,1)'/numel(s);
    vol(loop) = sum(eleVol(:))/(nelx*nely);
    sK = reshape(KE(:)*(Emin+(eleVol(:))'*(E0-Emin)),64*nelx*nely,1);
    K = sparse(iK,jK,sK); K = (K+K')/2;
    U(freedofs,1) = K(freedofs,freedofs)\F(freedofs,1);
    eleComp = reshape(sum((U(edofMat)*KE).*U(edofMat),2).*(Emin+(eleVol(:))*(E0-Emin)), nely, nelx);
    comp(loop) = sum(eleComp(:));
    %% DISPLAY RESULTS
    fprintf('No.%i,  Obj:%f,  Vol:%f\n',[loop,comp(loop),vol(loop)]);
    Vis_Result(Phi, comp, vol, loop)
    %% CONVERGENCE CHECK
    if loop>nRelax && abs(vol(loop)-volfrac)/volfrac<1e-3 && ...
            all(abs(comp(loop)-comp(loop-9:loop-1))/comp(loop)<1e-3)
        break;
    end
    %% LAGRANGE MULTIPLIER
    if loop<=nRelax
        vol_relax = vol(1)-(vol(1)-volfrac)*loop/nRelax;
    else
        vol_relax = volfrac;
    end
    %% LEVEL SET FUNCTION EVOLUTION
    delta = 10;
    indexDelta = (abs(Phi(:))<=delta);
    DeltaPhi = zeros(size(Phi));
    DeltaPhi(indexDelta) = 0.75/delta*(1-Phi(indexDelta).^2/delta^2);
    eleCompLR = [eleComp(:,1),eleComp]+[eleComp,eleComp(:,end)];
    nodeComp = ([eleCompLR;eleCompLR(end,:)]+[eleCompLR(1,:);eleCompLR])/4;
    df0dx = -G*DeltaPhi(:).*nodeComp(:);
    dfdx = G*DeltaPhi(:);
    lower = 2*(min(Alpha)); upper = 2*(max(Alpha));
    Alpha = OC_RBF(xval, G, lower, upper, vol_relax, nelx, nely, eleNode, df0dx, dfdx);
    gradPhi = sqrt((pGpX*Alpha).^2+(pGpY*Alpha).^2);
    Alpha = Alpha/mean(gradPhi(unique(eleNode((eleVol<1 & eleVol>0),:))));
    Phi = reshape(G*Alpha,nely+1,nelx+1);
    xval = Alpha;
end
end
%%
function coeffnew = OC_RBF(xold, G, lower, upper, volfrac, nelx, nely, eleNode, df0dx, dfdx)
move = 0.055; damp = 0.3;
l1 = 0; l2 = 100000; lmid = 0.5*(l2+l1);
while (l2-l1 > 1e-4)
    x = (xold - lower)./(upper - lower);
    xnew = max(0.000,max(x-move,min(1.,min(x+move,x.*(max(1e-12,-df0dx./(max(1e-12,dfdx.*lmid))).^damp)))));
    coeffnew = (xnew.*(upper - lower) + lower);
    tempphi = reshape(G*coeffnew,nely+1,nelx+1);
    eleVol = Volfrac(tempphi, eleNode);
    A0 = sum(eleVol(:));
    if A0 - volfrac*(nely*nelx) > 0
        l1 = lmid;
    else
        l2 = lmid;
    end
    lmid = 0.5*(l2+l1);
end
end
%%
function eleVol = Volfrac(Phi, eleNode)
[s,t] = meshgrid(-1:0.1:1,-1:0.1:1);
tmpPhi = (1-s(:)).*(1+t(:))/4*Phi(eleNode(:,1))'+(1+s(:)).*(1+t(:))/4*Phi(eleNode(:,2))'...
    +(1+s(:)).*(1-t(:))/4*Phi(eleNode(:,3))'+(1-s(:)).*(1-t(:))/4*Phi(eleNode(:,4))';
eleVol = sum(tmpPhi>=0,1)'/numel(s);
end
%%
function Vis_Result(Phi, comp, vol, loop)
bdwidth = 5; topbdwidth = 30;
set(0,'Units','pixels'); scnsize = get(0,'ScreenSize');
pos1 = [bdwidth, 3/5*scnsize(4) + bdwidth-50, scnsize(3)/2 - 2*bdwidth, 2*scnsize(4)/5 - (topbdwidth + bdwidth)];
h1 = figure(1); set(h1, 'Position', pos1, 'Color', [1, 1, 1]);
contourf(flipud(Phi), [0 0]); colormap([0.1 0.1 0.5]);
axis equal; axis off; grid off; pause(0.2);
pos2 = [pos1(1) + scnsize(3)/2, pos1(2), pos1(3), pos1(4)];
h2 = figure(2); set(h2, 'Position', pos2, 'Color', [1, 1, 1]);
surf(flipud(Phi)); shading interp; colormap(jet(256)); alpha(0.5); view([165,120]);
axis on; grid off; pause(0.2);
pos3 = [bdwidth, 1/10*scnsize(4) + bdwidth, scnsize(3)/2 - 2*bdwidth, 2*scnsize(4)/5 - (topbdwidth + bdwidth)];
h3 = figure(3); set(h3, 'Position', pos3, 'Color', [1, 1, 1]);
plot(comp(1:loop), '-rs', 'LineWidth', 2, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
xlabel('Iteration number'); ylabel('Objective -- J(x)'); title(['Number of Iterations: ', num2str(loop)]);
pos4 = [pos1(1) + scnsize(3)/2, pos3(2), pos3(3), pos3(4)];
h4 = figure(4); set(h4, 'Position', pos4, 'Color', [1, 1, 1]);
plot(vol(1:loop), '--bd', 'LineWidth', 2, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'b', 'MarkerSize',10);
xlabel('Iteration number'); ylabel('Volume -- V(x)'); title(['Number of Iterations: ', num2str(loop)]);
end