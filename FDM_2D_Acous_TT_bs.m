function [r_p,r_vx,r_vz, ptf,pbf,plf,prf, vxf,vzf,pf]...
         = FDM_2D_Acous_TT_bs(dg,Lx,Lz,dt,T,ord,dPML,vp,rho,wave,s_loc_g,is,r_loc_g)
%  Copyright (C) 2026 Center, All rights reserved.
%  author:   Wu Qiyu
%  last update:  Nov 01, 2025
%  purpose:  2DTDFD solution to acoustic wave equation with accuracy of 2-10
%            use the PML [save boundaries]
%
%  IN   dg,Lx,Lz    -- model space
%       dt,T        -- time interval & tital time steps
%       ord         -- spatial difference order
%       dPML        -- grid number of boundary, attenuation
%       vp,rho      -- material parameters
%       wave             -- wavelet
%       s_loc_g,r_loc_g  -- sources & receivers location
%       is               -- source number
%  OUT  r_p,r_vx,r_vz    -- seismogram
%       ptf,pbf,plf,prf  -- boundary data for reconstruction
%       vxf,vzf,pf       -- final timestep data for reconstruction

K = rho.*vp.^2;
[rn,~] = size(r_loc_g);
r_p = zeros(T,rn); r_vx = zeros(T,rn); r_vz = zeros(T,rn);

%% Solve High-order Differential Coefficient
Aim = [1;zeros(ord-1,1)];
M = zeros(ord);
for i = 1:ord
    M(i,:) = (1:2:2*ord).^(2*i-1);
end
C = (M\Aim)';

%% PML absorption layers
cR = 1e-4;  % Reflection coefficient (empirical)
% All-rounded
dx = zeros(Lz,Lx); dz = zeros(Lz,Lx);
dxl = zeros(Lz,dPML); dxr = zeros(Lz,dPML);  % left & right
dzb = zeros(dPML,Lx); dzt = zeros(dPML,Lx);  % bottom & top
for k = 1:dPML
    dxl(:,k) = vp(1:Lz,k).* (3/(2*dPML*dg) * log(1/cR) * ((dPML+1-k)/dPML)^2);
    dxr(:,k) = vp(1:Lz,Lx-dPML+k).* (3/(2*dPML*dg) * log(1/cR) * (k/dPML)^2);
    dzb(k,:) = vp(Lz-dPML+k,1:Lx).* (3/(2*dPML*dg) * log(1/cR) * (k/dPML)^2);
    dzt(dPML-k+1,:) = vp(dPML-k+1,1:Lx).* (3/(2*dPML*dg) * log(1/cR) * (k/dPML)^2);
end
dx(1:Lz,1:dPML) = dxl; dx(1:Lz,Lx-dPML+1:end) = dxr;
dz(Lz-dPML+1:end,1:Lx) = dzb;
dz(1:dPML,1:Lx) = dzt;
% in FD core
dx_fin1 = (1-0.5*dt*dx)./(1+0.5*dt*dx);  dz_fin1 = (1-0.5*dt*dz)./(1+0.5*dt*dz);
dx_fin2 = dt./(rho*dg.*(1+0.5*dt*dx));  dz_fin2 = dt./(rho*dg.*(1+0.5*dt*dz));
dx_fin3 = K.*dt./(dg*(1+0.5*dt*dx));  dz_fin3 = K.*dt./(dg*(1+0.5*dt*dz));

%% Initialize Displacement Fields
% for time-dimension only use second-order
p = zeros(Lz,Lx);
vx = zeros(Lz,Lx); vz = zeros(Lz,Lx);
ptf = zeros(5,Lx-2*dPML,T); pbf = zeros(5,Lx-2*dPML,T);
plf = zeros(Lz-2*dPML,5,T); prf = zeros(Lz-2*dPML,5,T);

%% Time Loop
for t = 1:T
    % Apply source  (pure P-wave source)
    p(s_loc_g(is,1),s_loc_g(is,2)) = p(s_loc_g(is,1),s_loc_g(is,2)) - wave(t);
 
    vx = dx_fin1.*vx;  vz = dz_fin1.*vz;
    for j = ord+1:Lz-ord
        for i = ord+1:Lx-ord
            for o = 1:ord
                vx(j,i) = vx(j,i) + dx_fin2(j,i)* C(o)* (p(j,i+o)-p(j,i-o+1));
                vz(j,i) = vz(j,i) + dz_fin2(j,i)* C(o)* (p(j+o,i)-p(j-o+1,i));
            end
        end
    end

    p = dx_fin1.*dz_fin1.*p;
    for j = ord+1:Lz-ord
        for i = ord+1:Lx-ord
            for o = 1:ord
                p(j,i) = p(j,i) + dx_fin3(j,i)* C(o)* (vx(j,i+o-1)-vx(j,i-o)) +...
                                  dz_fin3(j,i)* C(o)* (vz(j+o-1,i)-vz(j-o,i));
            end
        end
    end
    
    % Record seismic signal
    for k = 1:rn
        r_p(t,k) = p(r_loc_g(k,1),r_loc_g(k,2));
        r_vx(t,k) = vx(r_loc_g(k,1),r_loc_g(k,2));
        r_vz(t,k) = vz(r_loc_g(k,1),r_loc_g(k,2));
    end

    % Save boundary
    ptf(:,:,t) = p(dPML-4:dPML,dPML+1:Lx-dPML);
    pbf(:,:,t) = p(Lz-dPML+1:Lz-dPML+5,dPML+1:Lx-dPML);
    plf(:,:,t) = p(dPML+1:Lz-dPML,dPML-4:dPML);
    prf(:,:,t) = p(dPML+1:Lz-dPML,Lx-dPML+1:Lx-dPML+5);

    % Save final step
    if t == T
        % save field
        pf = p; vxf = vx; vzf = vz;
    end
end