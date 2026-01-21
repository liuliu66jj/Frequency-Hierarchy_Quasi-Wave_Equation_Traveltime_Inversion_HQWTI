function [P] = Back_Projection(region_size,dx,dz,location_source,location_receiver,travel_time)
%  Copyright (C) 2026 Center, All rights reserved.
%  author:  Shen Jian
%  last update:  Aug 26, 2025
%  purpose:  Back projection for crosshole straight ray travel time tomography

%   region_size = [len_x,len_z] and len_x/dx and len_z/dz must be intergal
%   location_source/location_receiver is a 1d matrix for z position
%   remember that sources at the left end and receivers at the right end,
%   the source and receiver is assumed to be placed in the middle of each model grid
%   travel_time is a 2d matrix, receiver(row)*source(col)

nx = region_size(1)/dx;
nz = region_size(2)/dz;
nz_source = floor(location_source./dz);
nz_receiver = floor(location_receiver./dz);
num_source = length(location_source);
num_receiver = length(location_receiver);
num_ray = num_source*num_receiver;
ray_length = zeros(nz,nx,num_ray);

for i =1:num_source
    for j = 1:num_receiver

        x = [1,nx]*dx;  % x coordination for source and receiver
        z = [nz_source(i),nz_receiver(j)]*dz;   % z coordination for source and receiver
        z_cross = interp1(x,z,(1.5:1:nx-0.5)*dx,'linear');     % find z coordination of crosspoint between ray path and grid_x
        cross_point1 = [[1*dx,(1.5:1:nx-0.5)*dx,nx*dx];[nz_source(i)*dz,z_cross,nz_receiver(j)*dz]];
        if nz_source(i)<nz_receiver(j)
            x_cross = interp1(z,x,(nz_source(i)+0.5:1:nz_receiver(j)-0.5)*dz,'linear');     % find x coordination of crosspoint between ray path and grid_z
            cross_point2 = [[1*dx,x_cross,nx*dx];[nz_source(i)*dz,(nz_source(i)+0.5:1:nz_receiver(j)-0.5)*dz,nz_receiver(j)*dz]];
        elseif nz_source(i)>nz_receiver(j)
            x_cross = interp1(z,x,(nz_source(i)-0.5:-1:nz_receiver(j)+0.5)*dz,'linear');
            cross_point2 = [[1*dx,x_cross,nx*dx];[nz_source(i)*dz,(nz_source(i)-0.5:-1:nz_receiver(j)+0.5)*dz,nz_receiver(j)*dz]];
        else
            cross_point2 = cross_point1;
        end

        cross_point = [cross_point1,cross_point2];
        cross_point = unique(cross_point','rows')';  % get rid of repeat point

        X = cross_point(1,:);Z = cross_point(2,:);[Xsorted,I] = sort(X);Zsorted = Z(I);
        cross_point(1,:) = Xsorted;
        cross_point(2,:) = Zsorted;
        raylength = sqrt(diff(cross_point(1,:)).^2+diff(cross_point(2,:)).^2);  % calculate ray path length in each grid
        vertice__X = round(cross_point(1,:));
        vertice__Z = round(cross_point(2,:));
        for k = 1:length(raylength)
            if nz_source(i)<nz_receiver(j)
                ray_length(vertice__Z(k),vertice__X(k),j+(i-1)*num_receiver) = raylength(k);  % assign ray path length to each grid
            elseif nz_source(i)>nz_receiver(j)
                ray_length(vertice__Z(k),vertice__X(k),j+(i-1)*num_receiver) = raylength(k);
            else
                ray_length(min(vertice__Z(k),nz),vertice__X(k),j+(i-1)*num_receiver) = raylength(k);
            end
        end

    end
end

% back project which is essentially ray length weighted average of travel T
ray_weight = ray_length./sum(ray_length,[1 2]);
data = travel_time(:);
data = reshape(data,1,1,length(data));
P = sum(ray_weight.*data,3)./sum(ray_length,3);
end