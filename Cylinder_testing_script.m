% -------------------------------------------------------------------------
% Cylinder testing script
% -------------------------------------------------------------------------
clear; clc;

% Load DNS fields Re = 100 cylinder in cross flow
load('test_vel\Re100_testfields.mat');
t = [0 0.026 0.026*2]; % time vector

% Mask inside the cylinder and specify Dirichlet conditions on top/bot boundaries
Mask_q = int8( x.^2 + y.^2 - (D/2)^2  < +1e-7) ;
Mask_q(1,:) = -1; Mask_q(end,:) = -1;
Mask = repmat(Mask_q,1,1,3);

% Compute derivatives
M = 1;
frame_ref = 'eul';
[ D,Drans ] = derive2D( x,y,u,v,t,Mask,rho,mu,frame_ref,M );

% Compute pressure
p_piv = zeros([size(x),3]);
for i = 1:3
    [ p_piv(:,:,i) ] = PoissonSolver( x,y,u(:,:,i),v(:,:,i),Drans.u,Drans.v,D.dpdx(:,:,i),D.dpdy(:,:,i),D.dpdxdx(:,:,i)+D.dpdydy(:,:,i),Mask(:,:,i),Uinf,rho);
end



