function grad = FDM_2D_Acous_grad_wp(dg,Lx,Lz,dt,T,ord,dPML,vp,rho,is,r_loc_g,r_p,...
                                     ptf,pbf,plf,prf,vxf,vzf,pf)
%  Copyright (C) 2026 Center, All rights reserved.
%  author:  Wu Qiyu
%  last update:  Nov 01, 2025
%  purpose:  Forward Propagate & Backward propagate → Gradient (cross-correlation)
%            [2DTDFD, acoustic]
%
%  IN   dg,Lx,Lz    -- model space
%       dt,T        -- time step
%       ord         -- spatial difference order
%       dPML        -- grid number of boundary, attenuation
%       vp,rho      -- material parameters
%       is          -- source number
%       r_loc_g     -- sources & receivers location
%       r_p         -- seismogram
%       ptf,pbf,plf,prf  -- boundary data for reconstruction
%       vxf,vzf,pf       -- final timestep data for reconstruction
% OUT   grad         -- gradient result

%% Initialize Displacement Fields (last snapshot)
% Forward Propagate Field
p = pf(:,:,is);    vx = vxf(:,:,is);   vz = vzf(:,:,is);
% Backward propagate Field
pb = zeros(Lz,Lx); vxb = zeros(Lz,Lx); vzb = zeros(Lz,Lx);

K = rho.*vp.^2;
[rn,~] = size(r_loc_g);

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

%% Forward & Reverse Propagation
grad = zeros(Lz,Lx);
for t = T-1:-1:1
    % Backward Propagate Field (Receiver --→ x)
    for ir = 1:rn
        pb(r_loc_g(ir,1),r_loc_g(ir,2)) = pb(r_loc_g(ir,1),r_loc_g(ir,2)) - r_p(t+1,ir,is);
    end

    vx = dx_fin1.*vx;  vz = dz_fin1.*vz;
    vxb = dx_fin1.*vxb;  vzb = dz_fin1.*vzb;
    for j = ord+1:Lz-ord
        for i = ord+1:Lx-ord
            for o = 1:ord
                vx(j,i) = vx(j,i) + dx_fin2(j,i)* C(o)* (p(j,i+o)-p(j,i-o+1));
                vz(j,i) = vz(j,i) + dz_fin2(j,i)* C(o)* (p(j+o,i)-p(j-o+1,i));

                vxb(j,i) = vxb(j,i) + dx_fin2(j,i)* C(o)* (pb(j,i+o)-pb(j,i-o+1));
                vzb(j,i) = vzb(j,i) + dz_fin2(j,i)* C(o)* (pb(j+o,i)-pb(j-o+1,i));
            end
        end
    end

    p_old = p;  pb_old = pb;
    p  = dx_fin1.*dz_fin1.*p;
    pb = dx_fin1.*dz_fin1.*pb;
    for j = ord+1:Lz-ord
        for i = ord+1:Lx-ord
            for o = 1:ord
                p(j,i) = p(j,i) + dx_fin3(j,i)* C(o)* (vx(j,i+o-1)-vx(j,i-o)) +...
                                  dz_fin3(j,i)* C(o)* (vz(j+o-1,i)-vz(j-o,i));

                pb(j,i) = pb(j,i) + dx_fin3(j,i)* C(o)* (vxb(j,i+o-1)-vxb(j,i-o)) +...
                                    dz_fin3(j,i)* C(o)* (vzb(j+o-1,i)-vzb(j-o,i));
            end
        end
    end

    p(dPML-4:dPML,dPML+1:Lx-dPML) = ptf(:,:,t,is);
    p(Lz-dPML+1:Lz-dPML+5,dPML+1:Lx-dPML) = pbf(:,:,t,is);
    p(dPML+1:Lz-dPML,dPML-4:dPML) = plf(:,:,t,is);
    p(dPML+1:Lz-dPML,Lx-dPML+1:Lx-dPML+5) = prf(:,:,t,is);
    
    grad_temp = (p(dPML+1:Lz-dPML,dPML+1:Lx-dPML)-p_old(dPML+1:Lz-dPML,dPML+1:Lx-dPML)).*...
                (pb(dPML+1:Lz-dPML,dPML+1:Lx-dPML)-pb_old(dPML+1:Lz-dPML,dPML+1:Lx-dPML))/dt^2;
    grad(dPML+1:Lz-dPML,dPML+1:Lx-dPML) = grad(dPML+1:Lz-dPML,dPML+1:Lx-dPML) + grad_temp;
end