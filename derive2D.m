function [ D,Drans ] = derive2D( x,y,u,v,t,Mask,rho,mu,frame_ref,M)
% Calculates Eulerian or Lagrangian derivatives of your velocity field for input into the instantaneous Poisson equation of RANS Poisson equation. J McClure Dec. 2017
% 
% Required Inputs:
% u:            3D array of time sequence of horizontal velocity (2D arrays) [m/s]
% v:            3D array of time sequence of vertical velocity (2D arrays) [m/s]
% t:            1D array time vector [s]
% x,y:          Grid  [m]
% Mask:         3D array of integer tags: solved regions as 0, masked with dirichlet boundary condition -1, masked with neumann boundary condition 1
% rho:          Fluid density [kg/m^3]
% mu:           Fluid dynamic viscosity, set to 0 to omit viscous terms [Pa s]
% frame_ref:    'eul' Eulerian or 'lagr' Lagrangian material acceleration calculation
% M:            time series kernel over which to evaluate the trajectories for the lagrangian frame (increasees the time step for evaluating the time derivative in the eulerian frame)
%
% Outputs:
% D: struct containing 3D arrays of instantaneous derivative fields
%   D.dudt,D.dvdt,D.dudx,D.dudy,D.dvdx,D.dvdy,D.dpdx,D.dpdy,D.dpdxdx,D.dpdydy,D.DuDt,D.DvDt,D.nabla2u,D.nabla2v
%
% Drans: struct containing 2D arrays of time-averaged derivative fields
%   Drans.u,Drans.v,Drans.dudx,Drans.dudy,Drans.dvdx,Drans.dvdy,Drans.nabla2u,Drans.nabla2v,Drans.DuDt,Drans.DvDt,Drans.dpdx,Drans.dpdy,Drans.dpdxdx,Drans.dpdydy,Drans.duudx,Drans.dvvdy,Drans.duvdx,Drans.duvdy
%--------------------------------------------------------------------------

% temporal and spatial separations
dx = abs( x(1,2) - x(1,1) );
dy = abs( y(2,1) - y(1,1) );
dt = abs( t(2) - t(1) );

switch frame_ref
    case 'eul'     
        [D.dudx,D.dudy,D.dvdx,D.dvdy,D.dudt,D.dvdt,D.nabla2u,D.nabla2v,D.DuDt,D.DvDt,D.dpdx,D.dpdy,D.dpdxdx,D.dpdydy] = CentralDiff(u,v,dx,dy,dt,M,abs(Mask),rho,mu); 
    case 'lagr'
        for i = 1:size(u,3)
            if (i-M) < 1
                M_temp = 2*floor(M/2);
                [D.DuDt(:,:,i),D.DvDt(:,:,i),D.dpdx(:,:,i),D.dpdy(:,:,i),D.dpdxdx(:,:,i),D.dpdydy(:,:,i)] = MatAccel(u(:,:,1:i+M_temp),v(:,:,1:i+M_temp),x,y,dx,dy,dt,abs(Mask(:,:,1:i+M_temp)),M_temp/2,rho,mu);
            elseif (i+M) > size(u,3)
                M_temp = 2*floor(M/2);
                [D.DuDt(:,:,i),D.DvDt(:,:,i),D.dpdx(:,:,i),D.dpdy(:,:,i),D.dpdxdx(:,:,i),D.dpdydy(:,:,i)] = MatAccel(u(:,:,i-M_temp:end),v(:,:,i-M_temp:end),x,y,dx,dy,dt,abs(Mask(:,:,i-M_temp:end)),M_temp/2,rho,mu);
            else
                [D.DuDt(:,:,i),D.DvDt(:,:,i),D.dpdx(:,:,i),D.dpdy(:,:,i),D.dpdxdx(:,:,i),D.dpdydy(:,:,i)] = MatAccel(u(:,:,i-M:i+M),v(:,:,i-M:i+M),x,y,dx,dy,dt,abs(Mask(:,:,i-M:i+M)),M,rho,mu);
            end   
        end
end

[Drans.u,Drans.v,Drans.dudx,Drans.dudy,Drans.dvdx,Drans.dvdy,Drans.nabla2u,Drans.nabla2v,Drans.DuDt,Drans.DvDt,Drans.dpdx,Drans.dpdy,Drans.dpdxdx,Drans.dpdydy,Drans.duudx,Drans.dvvdy,Drans.duvdx,Drans.duvdy] = CentralDiffRANS(u,v,dx,dy,abs(Mask),rho,mu);

end

function [u_x,u_y,v_x,v_y,u_t,v_t,nabla2u,nabla2v,DuDt,DvDt,p_x,p_y,p_xx,p_yy] = CentralDiff(u,v,dx,dy,dt,M,Mask,rho,mu)
% Calculates spatial derivatives of velocity field, handles Masked regions
% and boundaries with first order forward differences

% 3D array dimensions
[ m,n,k ] = size(u);
nf = m*n;

% mask
u(Mask==1) = 0; v(Mask==1) = 0;

% 1st spatial and temporal derivatives
[ u_x , u_y , ~ ] = gradient( u , dx , dy , dt );
[ v_x , v_y , ~ ] = gradient( v , dx , dy , dt );

% pre-allocate arrays
nabla2u = zeros(m,n,k); nabla2v = zeros(m,n,k);
DuDt = zeros(m,n,k); DvDt = zeros(m,n,k);
p_x = zeros(m,n,k); p_y = zeros(m,n,k);
p_xx = zeros(m,n,k); p_yy = zeros(m,n,k);
u_t = zeros(m,n,k); v_t = zeros(m,n,k);

% loop through fields and take into account mask and 2nd derivatives
for i = 1:k
    % compute temporal derivative
    if i < (M+1)
        u_t(:,:,i) = (u(:,:,i+M) - u(:,:,i))/(M*dt);
        v_t(:,:,i) = (v(:,:,i+M) - v(:,:,i))/(M*dt);
    elseif i > (k-M)
        u_t(:,:,i) = (u(:,:,i) - u(:,:,i-M))/(M*dt);
        v_t(:,:,i) = (v(:,:,i) - v(:,:,i-M))/(M*dt);
    else
        u_t(:,:,i) = (u(:,:,i+M) - u(:,:,i-M))/(2*M*dt);
        v_t(:,:,i) = (v(:,:,i+M) - v(:,:,i-M))/(2*M*dt);
    end
    
    % laplacian of the velocity components
    nabla2u(:,:,i) = 4*del2( u(:,:,i) , dx , dy );
    nabla2v(:,:,i) = 4*del2( v(:,:,i) , dx , dy );

    % identify boundaries of the mask
    id_nanbd = bwboundaries( Mask(:,:,i) , 'noholes' );
    bd = cat( 1 , id_nanbd{:} ); 
  
    if ~isempty(bd)
        % identifies points to the right/left/up/down of each mask point
        pleft  = [bd(:,1),bd(:,2)+1]; 
        pright = [bd(:,1),bd(:,2)-1];
        pdown  = [bd(:,1)+1,bd(:,2)];
        pup    = [bd(:,1)-1,bd(:,2)];
        
        [r,~] = find(pleft(:,2)==n+1);  pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n);      pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-1);    pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-2); pleft(r,:)=[];
        [r,~] = find(pright(:,2)==-1);  pright(r,:) = []; [r,~] = find(pright(:,2)==0);     pright(r,:) = []; [r,~] = find(pright(:,2)==1);     pright(r,:) = []; [r,~] = find(pright(:,2)==2); pright(r,:)=[];
        [r,~] = find(pdown(:,1)==m+1);  pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m);      pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-1);    pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-2); pdown(r,:)=[];
        [r,~] = find(pup(:,1)==-1);     pup(r,:)    = []; [r,~] = find(pup(:,1)==0);      pup(r,:)    = []; [r,~] = find(pup(:,1)==1);        pup(r,:)    = []; [r,~] = find(pup(:,1)==2); pup(r,:)=[];

        % 1st order fwd/bkwd differences at mask boundaries
        u_x(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = (u(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1))-u(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)))/dx;
        u_x(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1)) = (-u(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))+u(pleft(:,1)+(m)*pleft(:,2)+nf*(i-1)))/dx;
        v_x(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = (v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1))-v(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)))/dx;
        v_x(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1)) = (-v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))+v(pleft(:,1)+(m)*pleft(:,2)+nf*(i-1)))/dx;

        u_y(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) = (u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))-u(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)))/dy;
        u_y(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) = (-u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))+u(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)))/dy;
        v_y(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) = (v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))-v(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)))/dy;
        v_y(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) = (-v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))+v(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)))/dy;

        nabla2u(isnan(nabla2u))=0;
        nabla2v(isnan(nabla2v))=0;
        
        % 2nd order for the viscous terms
        %nabla2u(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = nabla2u(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) + (-u( pright(:,1)+m*(pright(:,2))+nf*(i-1) ) + 4*u( pright(:,1)+m*(pright(:,2)-1)+nf*(i-1) ) - 6*u(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)) + 4*u(pright(:,1)+m*(pright(:,2)-3)+nf*(i-1)) - u(pright(:,1)+m*(pright(:,2)-4)+nf*(i-1)) )/(dx^2);
        %nabla2u(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))   = nabla2u( pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1) ) + (-u( pleft(:,1)+m*(pleft(:,2)-2)+nf*(i-1) ) + 4*u( pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1) ) - 6*u( pleft(:,1)+m*pleft(:,2)+nf*(i-1) ) + 4*u( pleft(:,1)+m*(pleft(:,2)+1)+nf*(i-1) ) - u( pleft(:,1)+m*(pleft(:,2)+2)+nf*(i-1) ) )/(dx^2);
        %nabla2u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))   = nabla2u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) + (-u(pdown(:,1)-1+m*(pdown(:,2)-1)+nf*(i-1)) + 4*u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) - 6*u(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)) + 4*u(pdown(:,1)+2+m*(pdown(:,2)-1)+nf*(i-1)) - u(pdown(:,1)+3+m*(pdown(:,2)-1)+nf*(i-1)) )/(dy^2);
        %nabla2u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))       = nabla2u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) + (u(pup(:,1)+1+m*(pup(:,2)-1)+nf*(i-1)) + 4*u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) - 6*u(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)) + 4*u(pup(:,1)-2+m*(pup(:,2)-1)+nf*(i-1)) - u(pup(:,1)-3+m*(pup(:,2)-1)+nf*(i-1)))/(dy^2);

        %nabla2v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = nabla2v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) + (-v(pright(:,1)+m*(pright(:,2))+nf*(i-1)) + 4*v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) - 6*v(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)) + 4*v(pright(:,1)+m*(pright(:,2)-3)+nf*(i-1)) - v(pright(:,1)+m*(pright(:,2)-4)+nf*(i-1)) )/(dx^2);
        %nabla2v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))   = nabla2v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1)) + (-v(pleft(:,1)+m*(pleft(:,2)-2)+nf*(i-1)) + 4*v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1)) - 6*v(pleft(:,1)+(m)*pleft(:,2)+nf*(i-1)) + 4*v(pleft(:,1)+m*(pleft(:,2)+1)+nf*(i-1)) - v(pleft(:,1)+m*(pleft(:,2)+2)+nf*(i-1)) )/(dx^2);
        %nabla2v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))   = nabla2v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) + (-v(pdown(:,1)-1+m*(pdown(:,2)-1)+nf*(i-1)) + 4*v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) - 6*v(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)) + 4*v(pdown(:,1)+2+m*(pdown(:,2)-1)+nf*(i-1)) - v(pdown(:,1)+3+m*(pdown(:,2)-1)+nf*(i-1)) )/(dy^2);
        %nabla2v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))       = nabla2v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) + (-v(pup(:,1)+1+m*(pup(:,2)-1)+nf*(i-1)) + 4*v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) - 6*v(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)) + 4*v(pup(:,1)-2+m*(pup(:,2)-1)+nf*(i-1)) - v(pup(:,1)-3+m*(pup(:,2)-1)+nf*(i-1)) )/(dy^2);
        
        % 1st order differences
        nabla2u(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = nabla2u(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) + (3*u( pright(:,1)+m*(pright(:,2)-1)+nf*(i-1) ) - 3*u(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)) + u(pright(:,1)+m*(pright(:,2)-3)+nf*(i-1)))/(dx^2);
        nabla2u(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))   = nabla2u( pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1) ) + (3*u( pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1) ) - 3*u( pleft(:,1)+m*pleft(:,2)+nf*(i-1) ) + u( pleft(:,1)+m*(pleft(:,2)+1)+nf*(i-1) ) )/(dx^2);
        nabla2u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))   = nabla2u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) + (3*u(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) - 3*u(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)) + u(pdown(:,1)+2+m*(pdown(:,2)-1)+nf*(i-1)))/(dy^2);
        nabla2u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))       = nabla2u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) + (3*u(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) - 3*u(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)) + u(pup(:,1)-2+m*(pup(:,2)-1)+nf*(i-1)))/(dy^2);

        nabla2v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = nabla2v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) + (3*v(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) - 3*v(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)) + v(pright(:,1)+m*(pright(:,2)-3)+nf*(i-1)))/(dx^2);
        nabla2v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))   = nabla2v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1)) + (3*v(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1)) - 3*v(pleft(:,1)+(m)*pleft(:,2)+nf*(i-1)) + v(pleft(:,1)+m*(pleft(:,2)+1)+nf*(i-1)))/(dx^2);
        nabla2v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))   = nabla2v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) + (3*v(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1)) - 3*v(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)) + v(pdown(:,1)+2+m*(pdown(:,2)-1)+nf*(i-1)))/(dy^2);
        nabla2v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))       = nabla2v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) + (3*v(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1)) - 3*v(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)) + v(pup(:,1)-2+m*(pup(:,2)-1)+nf*(i-1)))/(dy^2);
    end
    
    % material accelerations
    DuDt(:,:,i) = u_t(:,:,i) + u(:,:,i).*u_x(:,:,i) + v(:,:,i).*u_y(:,:,i);
    DvDt(:,:,i) = v_t(:,:,i) + u(:,:,i).*v_x(:,:,i) + v(:,:,i).*v_y(:,:,i);

    % pressure gradients
    p_x(:,:,i) = -rho*DuDt(:,:,i) + mu*(nabla2u(:,:,i));
    p_y(:,:,i) = -rho*DvDt(:,:,i) + mu*(nabla2v(:,:,i));

    % pressure curvature
    [p_xx(:,:,i),~] = gradient( p_x(:,:,i) , dx ); 
    [~,p_yy(:,:,i)] = gradient( p_y(:,:,i) , dy );

    if ~isempty(bd)
        % first order at boundaries for 2nd derivs of pressure field
        p_xx(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1)) = (p_x(pright(:,1)+m*(pright(:,2)-1)+nf*(i-1))-p_x(pright(:,1)+m*(pright(:,2)-2)+nf*(i-1)))/dx;
        p_xx(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))   = (-p_x(pleft(:,1)+m*(pleft(:,2)-1)+nf*(i-1))+p_x(pleft(:,1)+(m)*pleft(:,2)+nf*(i-1)))/dx;
        p_yy(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))       = (p_y(pup(:,1)+m*(pup(:,2)-1)+nf*(i-1))-p_y(pup(:,1)-1+m*(pup(:,2)-1)+nf*(i-1)))/dy;
        p_yy(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))   = (-p_y(pdown(:,1)+m*(pdown(:,2)-1)+nf*(i-1))+p_y(pdown(:,1)+1+m*(pdown(:,2)-1)+nf*(i-1)))/dy;
    end
end

   % apply mask to grad fields
    u_x(logical(Mask)) = nan; u_y(logical(Mask)) = nan; nabla2u(logical(Mask)) = nan;
    v_x(logical(Mask)) = nan; v_y(logical(Mask)) = nan; nabla2v(logical(Mask)) = nan;
    DuDt(logical(Mask)) = nan; DvDt(logical(Mask)) = nan;
    p_x(logical(Mask)) = nan; p_y(logical(Mask)) = nan; p_xx(logical(Mask)) = nan; p_yy(logical(Mask)) = nan;
end


function [uavg,vavg,u_x,u_y,v_x,v_y,nabla2u,nabla2v,DuDt,DvDt,p_x,p_y,p_xx,p_yy,uu_x,vv_y,uv_x,uv_y] = CentralDiffRANS(u,v,dx,dy,Mask,rho,mu)
% Calculates spatial derivatives of RANS velocity field, handles Masked regions
% and boundaries with first order forward differences

% 3D array dimensions
[m,n,~] = size(u);

% compute mean and RANS statistics
uavg = mean(u,3); vavg = mean(v,3);
uprime = u - repmat(uavg,1,1,size(u,3));
vprime = v - repmat(vavg,1,1,size(v,3));
uu = mean(uprime.*uprime,3); vv = mean(vprime.*vprime,3); uv = mean(uprime.*vprime,3);

% mask
uavg(Mask(:,:,1)==1) = 0; vavg(Mask(:,:,1)==1) = 0;

% spatial derivatives
[ u_x , u_y ] = gradient( uavg , dx , dy );
[ v_x , v_y ] = gradient( vavg , dx , dy );
[ uu_x , ~ ] = gradient( uu , dx , dy );
[ ~ , vv_y ] = gradient( vv , dx , dy );
[ uv_x , uv_y ] = gradient( uv , dx , dy );
nabla2u = 4*del2( uavg , dx , dy );
nabla2v = 4*del2( vavg , dx , dy );

% identify boundaries of the mask
id_nanbd = bwboundaries( Mask(:,:,1) , 'noholes' );
bd = cat( 1 , id_nanbd{:} ); 
  
if ~isempty(bd)
    % identifies points to the right/left/up/down of each mask point
    pleft  = [bd(:,1),bd(:,2)+1]; 
    pright = [bd(:,1),bd(:,2)-1];
    pdown  = [bd(:,1)+1,bd(:,2)];
    pup    = [bd(:,1)-1,bd(:,2)];
        
    [r,~] = find(pleft(:,2)==n+1);  pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n);      pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-1);    pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-2); pleft(r,:)=[];
    [r,~] = find(pright(:,2)==-1);  pright(r,:) = []; [r,~] = find(pright(:,2)==0);     pright(r,:) = []; [r,~] = find(pright(:,2)==1);     pright(r,:) = []; [r,~] = find(pright(:,2)==2); pright(r,:)=[];
    [r,~] = find(pdown(:,1)==m+1);  pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m);      pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-1);    pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-2); pdown(r,:)=[];
    [r,~] = find(pup(:,1)==-1);     pup(r,:)    = []; [r,~] = find(pup(:,1)==0);      pup(r,:)    = []; [r,~] = find(pup(:,1)==1);        pup(r,:)    = []; [r,~] = find(pup(:,1)==2); pup(r,:)=[];

    % 1st order fwd/bkwd differences at mask boundaries
    u_x(pright(:,1)+m*(pright(:,2)-1)) = (uavg(pright(:,1)+m*(pright(:,2)-1))-uavg(pright(:,1)+m*(pright(:,2)-2)))/dx;
    u_x(pleft(:,1)+m*(pleft(:,2)-1)) = (-uavg(pleft(:,1)+m*(pleft(:,2)-1))+uavg(pleft(:,1)+(m)*pleft(:,2)))/dx;
    v_x(pright(:,1)+m*(pright(:,2)-1)) = (vavg(pright(:,1)+m*(pright(:,2)-1))-vavg(pright(:,1)+m*(pright(:,2)-2)))/dx;
    v_x(pleft(:,1)+m*(pleft(:,2)-1)) = (-vavg(pleft(:,1)+m*(pleft(:,2)-1))+vavg(pleft(:,1)+(m)*pleft(:,2)))/dx;

    u_y(pup(:,1)+m*(pup(:,2)-1)) = (uavg(pup(:,1)+m*(pup(:,2)-1))-uavg(pup(:,1)-1+m*(pup(:,2)-1)))/dy;
    u_y(pdown(:,1)+m*(pdown(:,2)-1)) = (-uavg(pdown(:,1)+m*(pdown(:,2)-1))+uavg(pdown(:,1)+1+m*(pdown(:,2)-1)))/dy;
    v_y(pup(:,1)+m*(pup(:,2)-1)) = (vavg(pup(:,1)+m*(pup(:,2)-1))-vavg(pup(:,1)-1+m*(pup(:,2)-1)))/dy;
    v_y(pdown(:,1)+m*(pdown(:,2)-1)) = (-vavg(pdown(:,1)+m*(pdown(:,2)-1))+vavg(pdown(:,1)+1+m*(pdown(:,2)-1)))/dy;
    
    uu_x(pright(:,1)+m*(pright(:,2)-1)) = (uu(pright(:,1)+m*(pright(:,2)-1))-uu(pright(:,1)+m*(pright(:,2)-2)))/dx;
    uu_x(pleft(:,1)+m*(pleft(:,2)-1)) = (-uu(pleft(:,1)+m*(pleft(:,2)-1))+uu(pleft(:,1)+(m)*pleft(:,2)))/dx;
    uv_x(pright(:,1)+m*(pright(:,2)-1)) = (uv(pright(:,1)+m*(pright(:,2)-1))-uv(pright(:,1)+m*(pright(:,2)-2)))/dx;
    uv_x(pleft(:,1)+m*(pleft(:,2)-1)) = (-uv(pleft(:,1)+m*(pleft(:,2)-1))+uv(pleft(:,1)+(m)*pleft(:,2)))/dx;
    
    vv_y(pup(:,1)+m*(pup(:,2)-1)) = (vv(pup(:,1)+m*(pup(:,2)-1))-vv(pup(:,1)-1+m*(pup(:,2)-1)))/dy;
    vv_y(pdown(:,1)+m*(pdown(:,2)-1)) = (-vv(pdown(:,1)+m*(pdown(:,2)-1))+vv(pdown(:,1)+1+m*(pdown(:,2)-1)))/dy;
    uv_y(pup(:,1)+m*(pup(:,2)-1)) = (uv(pup(:,1)+m*(pup(:,2)-1))-uv(pup(:,1)-1+m*(pup(:,2)-1)))/dy;
    uv_y(pdown(:,1)+m*(pdown(:,2)-1)) = (-uv(pdown(:,1)+m*(pdown(:,2)-1))+uv(pdown(:,1)+1+m*(pdown(:,2)-1)))/dy;
    
    nabla2u(isnan(nabla2u))=0;
    nabla2v(isnan(nabla2v))=0;
        
    % 1st order differences
    nabla2u(pright(:,1)+m*(pright(:,2)-1)) = nabla2u(pright(:,1)+m*(pright(:,2)-1)) + (3*uavg( pright(:,1)+m*(pright(:,2)-1) ) - 3*uavg(pright(:,1)+m*(pright(:,2)-2)) + uavg(pright(:,1)+m*(pright(:,2)-3)))/(dx^2);
    nabla2u(pleft(:,1)+m*(pleft(:,2)-1))   = nabla2u( pleft(:,1)+m*(pleft(:,2)-1)) + (3*uavg( pleft(:,1)+m*(pleft(:,2)-1) ) - 3*uavg( pleft(:,1)+m*pleft(:,2) ) + uavg( pleft(:,1)+m*(pleft(:,2)+1) ) )/(dx^2);
    nabla2u(pdown(:,1)+m*(pdown(:,2)-1))   = nabla2u(pdown(:,1)+m*(pdown(:,2)-1)) + (3*uavg(pdown(:,1)+m*(pdown(:,2)-1)) - 3*uavg(pdown(:,1)+1+m*(pdown(:,2)-1)) + uavg(pdown(:,1)+2+m*(pdown(:,2)-1)))/(dy^2);
    nabla2u(pup(:,1)+m*(pup(:,2)-1))       = nabla2u(pup(:,1)+m*(pup(:,2)-1)) + (3*uavg(pup(:,1)+m*(pup(:,2)-1)) - 3*uavg(pup(:,1)-1+m*(pup(:,2)-1)) + uavg(pup(:,1)-2+m*(pup(:,2)-1)))/(dy^2);

    nabla2v(pright(:,1)+m*(pright(:,2)-1)) = nabla2v(pright(:,1)+m*(pright(:,2)-1)) + (3*vavg(pright(:,1)+m*(pright(:,2)-1)) - 3*vavg(pright(:,1)+m*(pright(:,2)-2)) + vavg(pright(:,1)+m*(pright(:,2)-3)))/(dx^2);
    nabla2v(pleft(:,1)+m*(pleft(:,2)-1))   = nabla2v(pleft(:,1)+m*(pleft(:,2)-1)) + (3*vavg(pleft(:,1)+m*(pleft(:,2)-1)) - 3*vavg(pleft(:,1)+(m)*pleft(:,2)) + vavg(pleft(:,1)+m*(pleft(:,2)+1)))/(dx^2);
    nabla2v(pdown(:,1)+m*(pdown(:,2)-1))   = nabla2v(pdown(:,1)+m*(pdown(:,2)-1)) + (3*vavg(pdown(:,1)+m*(pdown(:,2)-1)) - 3*vavg(pdown(:,1)+1+m*(pdown(:,2)-1)) + vavg(pdown(:,1)+2+m*(pdown(:,2)-1)))/(dy^2);
    nabla2v(pup(:,1)+m*(pup(:,2)-1))       = nabla2v(pup(:,1)+m*(pup(:,2)-1)) + (3*vavg(pup(:,1)+m*(pup(:,2)-1)) - 3*vavg(pup(:,1)-1+m*(pup(:,2)-1)) + vavg(pup(:,1)-2+m*(pup(:,2)-1)))/(dy^2);
end
    
% material accelerations
DuDt = uavg.*u_x + vavg.*u_y + uu_x + uv_y;
DvDt = uavg.*v_x + vavg.*v_y + uv_x + vv_y;

% pressure gradients
p_x = -rho*DuDt + mu*nabla2u;
p_y = -rho*DvDt + mu*nabla2v;

% pressure curvature
[p_xx,~] = gradient( p_x , dx ); 
[~,p_yy] = gradient( p_y , dy );

if ~isempty(bd)
        % first order at boundaries for 2nd derivs of pressure field
        p_xx(pright(:,1)+m*(pright(:,2)-1)) = (p_x(pright(:,1)+m*(pright(:,2)-1))-p_x(pright(:,1)+m*(pright(:,2)-2)))/dx;
        p_xx(pleft(:,1)+m*(pleft(:,2)-1))   = (-p_x(pleft(:,1)+m*(pleft(:,2)-1))+p_x(pleft(:,1)+(m)*pleft(:,2)))/dx;
        p_yy(pup(:,1)+m*(pup(:,2)-1))       = (p_y(pup(:,1)+m*(pup(:,2)-1))-p_y(pup(:,1)-1+m*(pup(:,2)-1)))/dy;
        p_yy(pdown(:,1)+m*(pdown(:,2)-1))   = (-p_y(pdown(:,1)+m*(pdown(:,2)-1))+p_y(pdown(:,1)+1+m*(pdown(:,2)-1)))/dy;
end

% apply mask to grad fields
uu_x(logical(Mask(:,:,1))) = nan; uv_x(logical(Mask(:,:,1))) = nan; 
vv_y(logical(Mask(:,:,1))) = nan; uv_y(logical(Mask(:,:,1))) = nan; 
u_x(logical(Mask(:,:,1))) = nan; u_y(logical(Mask(:,:,1))) = nan; nabla2u(logical(Mask(:,:,1))) = nan;
v_x(logical(Mask(:,:,1))) = nan; v_y(logical(Mask(:,:,1))) = nan; nabla2v(logical(Mask(:,:,1))) = nan;
DuDt(logical(Mask(:,:,1))) = nan; DvDt(logical(Mask(:,:,1))) = nan;
p_x(logical(Mask(:,:,1))) = nan; p_y(logical(Mask(:,:,1))) = nan; p_xx(logical(Mask(:,:,1))) = nan; p_yy(logical(Mask(:,:,1))) = nan;
end



function [DuDt,DvDt,p_x,p_y,p_xx,p_yy] = MatAccel(u,v,x,y,dx,dy,dt,Mask,M,rho,mu)
% Iteratively calculates the material acceleration in a Lagrangian frame of reference. 
% u and v inputs are 3 dimensional arrays containing 2*M+1 velocity fields.
% meshgrid coordinates: x,y  and resolutions: dx dy dt.
% Method according to Exp. Fluids. Probsting et al, 2013

% array dimensions
[m,n,~] = size(u);

% insure mask is boolean
Mask = (Mask == 1);
u(Mask) = nan; v(Mask) = nan;

% initialize velocity differentials
delu_i = zeros(m,n,2*M); 
delv_i = zeros(m,n,2*M);

for i = 1:M % loops through dts
    
    % initialize trajectories @ t0
    x_f = x; x_b = x; 
    y_f = y; y_b = y; 
    
    % initilize particle velocities @ t0
    u_temp_f = u(:,:,M + 1); 
    v_temp_f = v(:,:,M + 1);
    u_temp_b = u(:,:,M + 1);
    v_temp_b = v(:,:,M + 1);
    
    for j = 1:i % first order trajectory from t0 ---> t0+i*dt or t0-i*dt and follow particle trajectory
        
        % trajectory prediction
        x_f = x_f + dt*u_temp_f;
        x_b = x_b - dt*u_temp_b;
        y_f = y_f + dt*v_temp_f;
        y_b = y_b - dt*v_temp_b;
        
        % velocity prediction
        u_temp_f = interp2(x,y,u(:,:,M + 1 + j),x_f,y_f,'linear');
        v_temp_f = interp2(x,y,v(:,:,M + 1 + j),x_f,y_f,'linear');
        u_temp_b = interp2(x,y,u(:,:,M + 1 - j),x_b,y_b,'linear');
        v_temp_b = interp2(x,y,v(:,:,M + 1 - j),x_b,y_b,'linear');
        
    end
    
    % compute velocity differentials following trajectory predictions    
    delu_i(:,:,M + 1 - i) = u_temp_b - u(:,:,M+1);
    delv_i(:,:,M + 1 - i) = v_temp_b - v(:,:,M+1);
    delu_i(:,:,M + i) = u_temp_f - u(:,:,M+1);
    delv_i(:,:,M + i) = v_temp_f - v(:,:,M+1);
    
end

% detect and neglect trajectories outside the domain
[col_nan] = find(isnan(delu_i + delv_i));
delu_i(col_nan) = 0;
delv_i(col_nan) = 0; 

% time differentials
delt_i(1,1,:) = [-M:-1,1:M]*dt;
delt_i = repmat(delt_i,m,n);
delt_i(col_nan) = 0;

% least square fit for material acceleration
DuDt = sum(delt_i.*delu_i,3)./( sum(delt_i.*delt_i,3) );
DvDt = sum(delt_i.*delv_i,3)./( sum(delt_i.*delt_i,3) );

% velocity laplacian
nabla2u = 4*del2( u(:,:,M+1) , dx , dy );
nabla2v = 4*del2( v(:,:,M+1) , dx , dy );
    
% identify boundaries of the mask at t0
id_nanbd = bwboundaries( Mask(:,:,M+1) , 'noholes' );
bd = cat( 1 , id_nanbd{:} ); 

if ~isempty(bd)
        % identifies points to the right/left/up/down of each mask point
        pleft  = [bd(:,1),bd(:,2)+1]; 
        pright = [bd(:,1),bd(:,2)-1];
        pdown  = [bd(:,1)+1,bd(:,2)];
        pup    = [bd(:,1)-1,bd(:,2)];
        
        [r,~] = find(pleft(:,2)==n+1);  pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n);      pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-1);    pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-2); pleft(r,:)=[];
        [r,~] = find(pright(:,2)==-1);  pright(r,:) = []; [r,~] = find(pright(:,2)==0);     pright(r,:) = []; [r,~] = find(pright(:,2)==1);     pright(r,:) = []; [r,~] = find(pright(:,2)==2); pright(r,:)=[];
        [r,~] = find(pdown(:,1)==m+1);  pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m);      pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-1);    pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-2); pdown(r,:)=[];
        [r,~] = find(pup(:,1)==-1);     pup(r,:)    = []; [r,~] = find(pup(:,1)==0);      pup(r,:)    = []; [r,~] = find(pup(:,1)==1);        pup(r,:)    = []; [r,~] = find(pup(:,1)==2); pup(r,:)=[];

        nabla2u(isnan(nabla2u))=0;
        nabla2v(isnan(nabla2v))=0;

        % 2nd order for the viscous terms
        %nabla2u(pright(:,1)+m*(pright(:,2)-1)) = nabla2u(pright(:,1)+m*(pright(:,2)-1)) + (-u( pright(:,1)+m*(pright(:,2)) ) + 4*u( pright(:,1)+m*(pright(:,2)-1) ) - 6*u(pright(:,1)+m*(pright(:,2)-2)) + 4*u(pright(:,1)+m*(pright(:,2)-3)) - u(pright(:,1)+m*(pright(:,2)-4)) )/(dx^2);
        %nabla2u(pleft(:,1)+m*(pleft(:,2)-1))   = nabla2u( pleft(:,1)+m*(pleft(:,2)-1) ) + (-u( pleft(:,1)+m*(pleft(:,2)-2) ) + 4*u( pleft(:,1)+m*(pleft(:,2)-1) ) - 6*u( pleft(:,1)+m*pleft(:,2)) + 4*u( pleft(:,1)+m*(pleft(:,2)+1) ) - u( pleft(:,1)+m*(pleft(:,2)+2) ) )/(dx^2);
        %nabla2u(pdown(:,1)+m*(pdown(:,2)-1))   = nabla2u(pdown(:,1)+m*(pdown(:,2)-1)) + (-u(pdown(:,1)-1+m*(pdown(:,2)-1) ) + 4*u(pdown(:,1)+m*(pdown(:,2)-1) ) - 6*u(pdown(:,1)+1+m*(pdown(:,2)-1)) + 4*u(pdown(:,1)+2+m*(pdown(:,2)-1)) - u(pdown(:,1)+3+m*(pdown(:,2)-1)) )/(dy^2);
        %nabla2u(pup(:,1)+m*(pup(:,2)-1))       = nabla2u(pup(:,1)+m*(pup(:,2)-1)) + (u(pup(:,1)+1+m*(pup(:,2)-1) ) + 4*u(pup(:,1)+m*(pup(:,2)-1) ) - 6*u(pup(:,1)-1+m*(pup(:,2)-1)) + 4*u(pup(:,1)-2+m*(pup(:,2)-1)) - u(pup(:,1)-3+m*(pup(:,2)-1)))/(dy^2);

        %nabla2v(pright(:,1)+m*(pright(:,2)-1)) = nabla2v(pright(:,1)+m*(pright(:,2)-1)) + (-v(pright(:,1)+m*(pright(:,2))) + 4*v(pright(:,1)+m*(pright(:,2)-1)) - 6*v(pright(:,1)+m*(pright(:,2)-2)) + 4*v(pright(:,1)+m*(pright(:,2)-3)) - v(pright(:,1)+m*(pright(:,2)-4)) )/(dx^2);
        %nabla2v(pleft(:,1)+m*(pleft(:,2)-1))   = nabla2v(pleft(:,1)+m*(pleft(:,2)-1)) + (-v(pleft(:,1)+m*(pleft(:,2)-2)) + 4*v(pleft(:,1)+m*(pleft(:,2)-1)) - 6*v(pleft(:,1)+(m)*pleft(:,2)) + 4*v(pleft(:,1)+m*(pleft(:,2)+1)) - v(pleft(:,1)+m*(pleft(:,2)+2)) )/(dx^2);
        %nabla2v(pdown(:,1)+m*(pdown(:,2)-1))   = nabla2v(pdown(:,1)+m*(pdown(:,2)-1)) + (-v(pdown(:,1)-1+m*(pdown(:,2)-1)) + 4*v(pdown(:,1)+m*(pdown(:,2)-1)) - 6*v(pdown(:,1)+1+m*(pdown(:,2)-1)) + 4*v(pdown(:,1)+2+m*(pdown(:,2)-1)) - v(pdown(:,1)+3+m*(pdown(:,2)-1)) )/(dy^2);
        %nabla2v(pup(:,1)+m*(pup(:,2)-1))       = nabla2v(pup(:,1)+m*(pup(:,2)-1)) + (-v(pup(:,1)+1+m*(pup(:,2)-1)) + 4*v(pup(:,1)+m*(pup(:,2)-1)) - 6*v(pup(:,1)-1+m*(pup(:,2)-1)) + 4*v(pup(:,1)-2+m*(pup(:,2)-1)) - v(pup(:,1)-3+m*(pup(:,2)-1)) )/(dy^2);       
        
        % 1st order for the viscous terms
        nabla2u(pright(:,1)+m*(pright(:,2)-1)) = nabla2u(pright(:,1)+m*(pright(:,2)-1)) + (3*u( pright(:,1)+m*(pright(:,2)-1)) - 3*u(pright(:,1)+m*(pright(:,2)-2)) + u(pright(:,1)+m*(pright(:,2)-3)))/(dx^2);
        nabla2u(pleft(:,1)+m*(pleft(:,2)-1))   = nabla2u(pleft(:,1)+m*(pleft(:,2)-1) ) + (3*u( pleft(:,1)+m*(pleft(:,2)-1)) - 3*u( pleft(:,1)+m*pleft(:,2)) + u( pleft(:,1)+m*(pleft(:,2)+1)) )/(dx^2);
        nabla2u(pdown(:,1)+m*(pdown(:,2)-1))   = nabla2u(pdown(:,1)+m*(pdown(:,2)-1)) + (3*u(pdown(:,1)+m*(pdown(:,2)-1)) - 3*u(pdown(:,1)+1+m*(pdown(:,2)-1)) + u(pdown(:,1)+2+m*(pdown(:,2)-1)))/(dy^2);
        nabla2u(pup(:,1)+m*(pup(:,2)-1))       = nabla2u(pup(:,1)+m*(pup(:,2)-1)) + (3*u(pup(:,1)+m*(pup(:,2)-1)) - 3*u(pup(:,1)-1+m*(pup(:,2)-1)) + u(pup(:,1)-2+m*(pup(:,2)-1)))/(dy^2);

        nabla2v(pright(:,1)+m*(pright(:,2)-1)) = nabla2v(pright(:,1)+m*(pright(:,2)-1)) + (3*v(pright(:,1)+m*(pright(:,2)-1)) - 3*v(pright(:,1)+m*(pright(:,2)-2)) + v(pright(:,1)+m*(pright(:,2)-3)))/(dx^2);
        nabla2v(pleft(:,1)+m*(pleft(:,2)-1))   = nabla2v(pleft(:,1)+m*(pleft(:,2)-1)) + (3*v(pleft(:,1)+m*(pleft(:,2)-1)) - 3*v(pleft(:,1)+(m)*pleft(:,2)) + v(pleft(:,1)+m*(pleft(:,2)+1)))/(dx^2);
        nabla2v(pdown(:,1)+m*(pdown(:,2)-1))   = nabla2v(pdown(:,1)+m*(pdown(:,2)-1)) + (3*v(pdown(:,1)+m*(pdown(:,2)-1)) - 3*v(pdown(:,1)+1+m*(pdown(:,2)-1)) + v(pdown(:,1)+2+m*(pdown(:,2)-1)))/(dy^2);
        nabla2v(pup(:,1)+m*(pup(:,2)-1))       = nabla2v(pup(:,1)+m*(pup(:,2)-1)) + (3*v(pup(:,1)+m*(pup(:,2)-1)) - 3*v(pup(:,1)-1+m*(pup(:,2)-1)) + v(pup(:,1)-2+m*(pup(:,2)-1)))/(dy^2);
   
end

% pressure gradients
p_x = -rho*DuDt + mu*nabla2u;
p_y = -rho*DvDt + mu*nabla2v;
DuDt(isnan(DuDt)) = 0; DvDt(isnan(DvDt)) = 0;
p_x(isnan(p_x)) = 0; p_y(isnan(p_y)) = 0;

% pressure curvatures
p_xx = gradient(p_x,dx);
[~,p_yy] = gradient(p_y,dy);

id_nanbd = bwboundaries(Mask(:,:,M+1),'noholes');
bd = cat(1,id_nanbd{:}); % identifies boundary points of the mask

if ~isempty(bd)
    % identifies points to the right/left/up/down of each mask point
    pleft = [bd(:,1),bd(:,2)+1]; 
    pright = [bd(:,1),bd(:,2)-1];
    pdown = [bd(:,1)+1,bd(:,2)];
    pup = [bd(:,1)-1,bd(:,2)];
    
    [r,~] = find(pleft(:,2)==n+1);  pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n);      pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-1);    pleft(r,:)  = []; [r,~] = find(pleft(:,2)==n-2); pleft(r,:)=[];
    [r,~] = find(pright(:,2)==-1);  pright(r,:) = []; [r,~] = find(pright(:,2)==0);     pright(r,:) = []; [r,~] = find(pright(:,2)==1);     pright(r,:) = []; [r,~] = find(pright(:,2)==2); pright(r,:)=[];
    [r,~] = find(pdown(:,1)==m+1);  pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m);      pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-1);    pdown(r,:)  = []; [r,~] = find(pdown(:,1)==m-2); pdown(r,:)=[];
    [r,~] = find(pup(:,1)==-1);     pup(r,:)    = []; [r,~] = find(pup(:,1)==0);      pup(r,:)    = []; [r,~] = find(pup(:,1)==1);        pup(r,:)    = []; [r,~] = find(pup(:,1)==2); pup(r,:)=[];

    % first order at boundaries for 2nd derivs of pressure field
    p_xx(pright(:,1)+m*(pright(:,2)-1)) = (p_x(pright(:,1)+m*(pright(:,2)-1)) - p_x(pright(:,1)+m*(pright(:,2)-2)))/dx;
    p_xx(pleft(:,1)+m*(pleft(:,2)-1)) = (-p_x(pleft(:,1)+m*(pleft(:,2)-1)) + p_x(pleft(:,1)+(m)*pleft(:,2)))/dx;
    p_yy(pup(:,1)+m*(pup(:,2)-1)) = (p_y(pup(:,1)+m*(pup(:,2)-1)) - p_y(pup(:,1)-1+m*(pup(:,2)-1)))/dy;
    p_yy(pdown(:,1)+m*(pdown(:,2)-1)) = (-p_y(pdown(:,1)+m*(pdown(:,2)-1)) + p_y(pdown(:,1)+1+m*(pdown(:,2)-1)))/dy;
end

DuDt(logical(Mask(:,:,M+1))) = nan; DvDt(logical(Mask(:,:,M+1))) = nan;
p_x(logical(Mask(:,:,M+1))) = nan; p_y(logical(Mask(:,:,M+1))) = nan; 
p_xx(logical(Mask(:,:,M+1))) = nan; p_yy(logical(Mask(:,:,M+1))) = nan;
end

