function [rho_clustered,x_idx,center] = cluster_density_improved(rho,nCluster,rho_min,alpha)

if nargin < 3
    rho_min = 1e-3;
end
if nargin < 4
    alpha = 1.2;
end
rho1 = rho(:);
N = numel(rho);
%% ----------------------------------------------------
void_idx = rho1 <= rho_min;
N_solid = sum(void_idx(:)); 
%% ----------------------------------------------------
% 方法一：排序
% [rho_sort,idx_sort] = sort(rho1);
% 
% Ns = N - N_solid;
% pos = (1:Ns)'/Ns;
% group = ceil((nCluster-(N_solid~=0))*(pos.^alpha))+(N_solid~=0);
% group = [ones(N_solid,1);group];
% 
% rho_clustered = zeros(N,1);
% center = accumarray(group,rho_sort(:),[],@mean);
% 
% rho_clustered(idx_sort) = center(group);
% rho_clustered = reshape(rho_clustered,size(rho));
% 
% x_idx = sparse((1:N)',group,1,N,nCluster);
% x_idx(idx_sort,:) = x_idx; % 储存每一类的坐标
% 方法二：区间
% edges = [0,linspace(1e-6,0.98,nCluster),1];
edges = [0,linspace(1e-3,1,nCluster+1)];
group = discretize(rho,edges);
center = accumarray(group(:),rho(:),[],@mean);
rho_clustered = center(group);
rho_clustered = reshape(rho_clustered,size(rho));
x_idx = sparse((1:N)',group,1,N,nCluster+1);
if center(1)<1e-3
    center = center(2:end);
    x_idx = x_idx(:,2:end);
end
end