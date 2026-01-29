function [ u_err,v_err ] = PIV_error( u,v,err_flow,err_peak,dx,dy,dt,ov,smooth )
% Generates realistic syntheric PIV errors according to the model in
% McClure and Yarusevych 2017 - Instantaneous PIV/PTV-based pressure gradient estimation a framework for error analysis and correction

% Required Inputs:
% u:        2D array of x velocity snapshot
% v:        2D array of y velocity snapshot
% err_flow: random error component (0.1-0.2 typ) proportional to flow gradient magnitude, specified as fraction of maximum velocity on the domain
% err_peak: random error component (0.02-0.1 typ) uniform, specified as error in pixel displacement and converted to velocity error by err_peak*dx/((1-ov)16*dt)
% dx,dy:    grid spacings [m]
% dt:       pulse time separation (affects random error magnitude, be careful)
% ov:       simulate correlated errors for window overlap (e.g, 0.5 for 50% window overlap, 0.75 for 75% window overlap)
% smooth:   bias error, 'y' apply an additional smoothing over the window size, 'n' don't apply smoothing
% 
% Outputs:
% u_err: synthetic erroneous x velocity
% v_err: synthetic erroneous y velocity

% generate correlated error using a triangle function to model the autocorrelation of PIV errors
[ ~,corr1,corr2] = Correlated_Err( u,v,err_flow,err_peak,dx,dy,dt,ov); 

switch smooth
    case 'n'
        u_err = u + corr1; 
        v_err = v + corr2;
    case 'y'
        % construct filter kernel h
        d_ov = 1/(1 - ov);
        d_lim = ceil(d_ov);
        
        h = zeros(2*d_lim - 1 , 2*d_lim - 1);
        for i = -d_lim + 1 : d_lim - 1
            for j = -d_lim + 1 : d_lim - 1
                h(j + d_lim,i + d_lim) = (d_ov - abs(i))*(d_ov - abs(j))/(d_ov^2);
            end
        end
        % normalize kernel
        h = h/sum(h(:)); 
        
        % smooth and add error
        u_smooth = filter2(h,u); 
        v_smooth = filter2(h,v); 
        u_err = u_smooth + corr1; 
        v_err = v_smooth + corr2;
end

end

function [ L,corr1,corr2] = Correlated_Err(u,v,err_flow,err_peak,dx,dy,dt,overlap)
% generates PIV correlated error for different window sizes
% err_peak is in pixels, random displacement error
% err_flow is in % of max gradient
% dx is vector pitch in [m]
% dt is pulse separation [s]
% overlap is a fraction 0-1

[m,n] = size(u);
ovfac = 1/(1-overlap);
ovIdx = ceil(ovfac-1);

% compute the vector gradient tensor
[dudx,dudy] = gradient(u,dx,dy); [dvdx,dvdy] = gradient(v,dx,dy);
VGT = sqrt(dudx.^2+dudy.^2+dvdx.^2+dvdy.^2);

% model of random error magnitude
sigma = err_flow*max( sqrt(u(:).^2 + v(:).^2) )*VGT/max( VGT(:) ) + err_peak*ovfac*dx/(16*dt);

% build correlation matrix
sigma_l = reshape(sigma,[],1);
[xind,yind] = meshgrid(1:n,1:m);
xind_l = reshape(xind,[],1); 
yind_l = reshape(yind,[],1);

dex = 1;
ind1 = zeros(m*n,1); ind2 = zeros(m*n,1); val = zeros(m*n,1);
for i = 1:n
    for j = 1:m
    % this loop populates 3x3 window around i
    ind = (i-1)*m+j;
        for q = -ovIdx:ovIdx
            for k = -ovIdx:ovIdx
                if ((i+q) > 0 && (i+q) < (n+1) && (j+k) > 0 && (j+k) < (m+1))
                    ind_c = (i + q - 1)*m + j + k;
                    acorr = PIV_autocorr( abs(xind_l(ind)-xind_l(ind_c)),abs(yind_l(ind)-yind_l(ind_c)),overlap ); 
                    ind1(dex) = ind;
                    ind2(dex) = ind_c;
                    val(dex) = acorr*sigma_l(ind)*sigma_l(ind_c);
                    dex = dex+1;
                end
            end
        end
    end
end
S = sparse(ind1,ind2,val);
clear ind1 ind2 val 


% Cholesky decomposition to transform uncorrelated errors to correlated errors
A = (S+S')/2;
L = chol(A,'lower');

uncorr = rand(n*m,1)*2-1;
corr1 = reshape(L*uncorr,m,n);

uncorr = rand(n*m,1)*2-1;
corr2 = reshape(L*uncorr,m,n);

end

function [ acorr ] = PIV_autocorr( di,dj,ov )
% diff in i direction, diff in j direction, overlap factor
d_ov = 1/(1 - ov);
d_lim = ceil(d_ov);
if (di >= d_lim || dj >= d_lim)
    acorr = 0;
else
    WS = d_ov;
    acorr = (WS - di)*(WS - dj)/WS^2;
end
end

