% Test script for PIV-based pressure method development, tests spatial convergence of solver. Analytic solution for a Taylor vortex. J McClure 2017 -----------

clear; clc;

% toggle synthetic errors
adderror = 'y';

% fluid parameters for the Taylor vortex
nu = 1*10^(-6); rho = 1000;  mu = nu*rho; Uinf = 0; L = 8*10^(-3);

% range of spatial resolutions dx/L
range = 2.^( -4.5:-0.25:-7);

% initialize error metrics
err_p = zeros(1,length(range));
err_p_mask = zeros(1,length(range));
err_p_lagr = zeros(1,length(range));
err_p_lagr_mask = zeros(1,length(range));

% loop through poisson solution over a range of spatial resolutions
for i = 1:length(range)
    
    % resolutions
    dx = L*range(i);
    dy = dx*2;
    dt = 0.02;
    t = [0.5-dt,0.5,0.5+dt];
    
    % Grid gen
    xL = -L/2:dx:L/2; 
    yL = -L/2:dy:L/2;
    [x,y] = meshgrid(xL,yL);
    r = sqrt(x.^2+y.^2);
    theta = atan2(y,x);

    % Exact velocity/pressure fields for Taylor vortex
    u(:,:,1) = -sin(theta).*((75*10^(-6))*r/(8*pi*nu*t(1)^2)).*exp(-r.^2/(4*nu*t(1)));
    v(:,:,1) = cos(theta).*((75*10^(-6))*r/(8*pi*nu*t(1)^2)).*exp(-r.^2/(4*nu*t(1)));
    
    u(:,:,2) = -sin(theta).*((75*10^(-6))*r/(8*pi*nu*t(2)^2)).*exp(-r.^2/(4*nu*t(2)));
    v(:,:,2) = cos(theta).*((75*10^(-6))*r/(8*pi*nu*t(2)^2)).*exp(-r.^2/(4*nu*t(2)));
    p = -(rho*(75*10^(-6))^2)/(64*pi^2*nu*t(2)^3)*exp(-r.^2/(2*nu*t(2)));
    
    u(:,:,3) = -sin(theta).*((75*10^(-6))*r/(8*pi*nu*t(3)^2)).*exp(-r.^2/(4*nu*t(3)));
    v(:,:,3) = cos(theta).*((75*10^(-6))*r/(8*pi*nu*t(3)^2)).*exp(-r.^2/(4*nu*t(3)));

    if strcmp(adderror,'y')
        [ u(:,:,1),v(:,:,1) ] = PIV_error( u(:,:,1),v(:,:,1),0.1,0.03,dx,dy,dt,0.75,'n' );
        [ u(:,:,2),v(:,:,2) ] = PIV_error( u(:,:,2),v(:,:,2),0.1,0.03,dx,dy,dt,0.75,'n' );
        [ u(:,:,3),v(:,:,3) ] = PIV_error( u(:,:,3),v(:,:,3),0.1,0.03,dx,dy,dt,0.75,'n' );
    end

    uavg = mean(u,3); vavg = mean(v,3);
    [m,n] = size(x); 

    % pressure solver conditions

    Mask = int8(zeros(m,n)); 
    Mask(1:end,1) = -1; Mask(1:end,end) = -1; Mask(1,1:end) = -1; Mask(end,1:end) = -1;
    Mask = repmat(Mask,1,1,3);
    
    frame_ref = 'eul';          % reference frame for mat accel calculation
    M = 1;                      % time kernel size 

    % unmasked solution eulerian
    [ D,Drans ] = derive2D( x,y,u,v,t,Mask,rho,mu,frame_ref,M );
    [ p_pois ] = PoissonSolver( x,y,u(:,:,2),v(:,:,2),Drans.u,Drans.v,D.dpdx(:,:,2),D.dpdy(:,:,2),D.dpdxdx(:,:,2)+D.dpdydy(:,:,2),Mask(:,:,2),Uinf,rho);
  
    % unmasked solution lagrangian
    frame_ref = 'lagr';
    [ D,Drans] = derive2D( x,y,u,v,t,Mask,rho,mu,frame_ref,M );
    [ p_pois_lagr ] = PoissonSolver( x,y,u(:,:,2),v(:,:,2),Drans.u,Drans.v,D.dpdx(:,:,2),D.dpdy(:,:,2),D.dpdxdx(:,:,2)+D.dpdydy(:,:,2),Mask(:,:,2),Uinf,rho);
  
    % masked solution lagrangian
    Mask = int8(zeros(m,n));   
    Mask( logical((x < -L/3).*(x > -L).*(y < -L/3).*(y > -L)) ) = 1;
    Mask( logical((x > L/3).*(x < L).*(y < -L/3).*(y > -L)) ) = 1;
    Mask( logical((x < -L/7).*(x > -L/6).*(y < -L/10).*(y > -L/3)) ) = 1;
    Mask( logical((x < (-L/7+L/6) ).*(x > (-L/6+L/6) ).*(y < -L/10).*(y > -L/3)) ) = 1;
    Mask( logical((x > -L/6 ).*(x < (-L/7+L/6) ).*(y < -L/4).*(y > -L/3)) ) = 1;
    Mask = repmat(Mask,1,1,3);
     
    [ D,Drans ] = derive2D( x,y,u,v,t,Mask,rho,mu,frame_ref,M );
    [ p_pois_lagr_mask ] = PoissonSolver( x,y,u(:,:,2),v(:,:,2),Drans.u,Drans.v,D.dpdx(:,:,2),D.dpdy(:,:,2),D.dpdxdx(:,:,2)+D.dpdydy(:,:,2),Mask(:,:,2),Uinf,rho);
 
    % masked solution eulerian
    frame_ref = 'eul';
    [ D,Drans] = derive2D( x,y,u,v,t,Mask,rho,mu,frame_ref,M );
    [ p_pois_mask ] = PoissonSolver( x,y,u(:,:,2),v(:,:,2),Drans.u,Drans.v,D.dpdx(:,:,2),D.dpdy(:,:,2),D.dpdxdx(:,:,2)+D.dpdydy(:,:,2),Mask(:,:,2),Uinf,rho);
  
    p_pois_lagr_mask( Mask(:,:,2)==1 ) = nan; 
    p_pois_mask( Mask(:,:,2)==1 ) = nan; 
    
    % track error deviations
    err_p(i) = std( p_pois(:) - p(:) , 1 );
    err_p_lagr(i) = std( p_pois_lagr(:) - p(:) , 1 );
    err_p_mask(i) = nanstd( p_pois_mask(:) - p(:) , 1 );
    err_p_lagr_mask(i) = nanstd( p_pois_lagr_mask(:) - p(:) , 1 );
    clc
    disp([num2str(100*(i/length(range))),'%'])
    clear u v
end

% generate figure showing spatial convergence and pressure fields at the finest resolution
figure('Position',[100 100 1300 500])
subplot(2,3,[1,4]);
loglog(range,100*err_p,'ko--')
hold on
loglog(range,100*err_p_lagr,'ksq--')
loglog(range,100*err_p_mask,'ro--')
loglog(range,100*err_p_lagr_mask,'rsq--')
loglog(range,100*range.^2,'k--')
xlabel('$\delta x/L$','interpreter','latex','Fontsize',16);
ylabel('$\epsilon_p/|p_{min}|$ \%','interpreter','latex','Fontsize',16);
legend({'Poisson Eq unmasked Eul','Poisson Eq unmasked Lagr','Poisson Eq masked Eul','Poisson Eq masked Lagr','Second order convergence'},'interpreter','latex','location','northwest','Fontsize',12)
legend boxoff
subplot(2,3,2);
contourf(x/L,y/L,p_pois,17)
xlabel('$x/L$','interpreter','latex','Fontsize',16);
ylabel('$y/L$','interpreter','latex','Fontsize',16);
legend({'Poisson Eq unmasked Eul'},'interpreter','latex','location','northwest','Fontsize',12)
legend boxoff
axis equal
subplot(2,3,3);
contourf(x/L,y/L,p_pois_mask,17)
xlabel('$x/L$','interpreter','latex','Fontsize',16);
ylabel('$y/L$','interpreter','latex','Fontsize',16);
legend({'Poisson Eq masked Eul'},'interpreter','latex','location','northwest','Fontsize',12)
legend boxoff
axis equal
subplot(2,3,5);
contourf(x/L,y/L,p_pois_lagr,17)
xlabel('$x/L$','interpreter','latex','Fontsize',16);
ylabel('$y/L$','interpreter','latex','Fontsize',16);
legend({'Poisson Eq unmasked Lagr'},'interpreter','latex','location','northwest','Fontsize',12)
legend boxoff
axis equal
subplot(2,3,6);
contourf(x/L,y/L,p_pois_lagr_mask,17)
xlabel('$x/L$','interpreter','latex','Fontsize',16);
ylabel('$y/L$','interpreter','latex','Fontsize',16);
legend({'Poisson Eq masked Lagr'},'interpreter','latex','location','northwest','Fontsize',12)
legend boxoff
axis equal

