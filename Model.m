%  Copyright (C) 2026 Center, All rights reserved.
%  author:  Wu Qiyu
%  last update:  Jan 20, 2026
%  purpose:  Initial model establishment

clear; clc;

%% Initial Model (by Back projection, real data)
% load traveltime data first  (unit: second)

cross_dis = 105;  % span
dx = 1;  dz = 1;  % unit grid
reg_size = [cross_dis+1,63];
loc_s = 1:2:63;  loc_rc = 1:2:63;  % 1D, depth only, source-left, receiver-right
[sp_ini] = Back_Projection(reg_size,dx,dz,loc_s,loc_rc,first_arl);

vp_ini1 = 1./sp_ini;
[X,Y] = meshgrid(0:cross_dis,0:reg_size(2)-1);
dg = 0.2;
[Xq,Yq] = meshgrid(0:dg:cross_dis,0:dg:reg_size(2)-1);
vp_ini = interp2(X,Y,vp_ini1,Xq,Yq);

rho_ini = 2200*ones(size(vp_ini));  % constant density model
[Lz,Lx] = size(vp_ini);

figure(2);
subplot(121); imagesc(vp_ini); colorbar(); clim([1000 6500]); colormap('turbo')
subplot(122); imagesc(rho_ini); colorbar(); colormap('turbo')
