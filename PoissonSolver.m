function [p] = PoissonSolver( x,y,u,v,uavg,vavg,p_x,p_y,S,Mask,Uinf,rho)
% Planar Poisson Solver for Pressure - J. McClure 2017
% Input on a rectangular domain.
%
% Required Inputs:
% x, y:         2D arrays of coordinate grid [m] 
% u, v:         2D arrays of velocity components [m/s]
% uavg, vavg:   2D arrays of ensemble averaged velocity components [m/s] (used only when Bernoulli based Dirichlet boundary conditions are present)
% p_x, p_y:     2D arrays of pressure gradient estimates [Pa/m]
% S:            2D array of Poisson equation source term [Pa/m^2]
% Mask:         2D array containing integer tags: solved regions as 0, masked with dirichlet boundary condition -1, masked with neumann boundary condition 1
% Uinf:         Free-stream velocity [m/s] (used only when Bernoulli based Dirichlet boundary conditions are present
% rho:          Fluid density [kg/m^3]

% Outputs:
% p:            2D array pressure solution [Pa]
%--------------------------------------------------------------------------

% grid spacings
dx = abs(x(1,2) - x(1,1));
dy = abs(y(2,1) - y(1,1));

% size of domain
[n2,n1] = size(Mask);     
dim = (n1*n2);

% identify boundaries of the PIV mask
id_nanbd = bwboundaries(Mask,'noholes');
bd = cat(1,id_nanbd{:});
if ~isempty(bd)
    bd_lin = (bd(:,2) - 1)*n2 + bd(:,1);    
    bd_n = bd_lin( Mask(bd_lin) == 1 );  % neumann marked linear indices
    bd_d = bd_lin( Mask(bd_lin) == -1 ); % dirichlet marked linear indices
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  fast construct finite difference matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% classify domain points according to bc type, bc orientation, not solved, or simple domain point.

% default Neumann conditions marked on outer boundaries 
id_bottom = (linspace(n1*n2-n2,n2+n2,n1-2))';
id_right  = (linspace(n1*n2-n2+2,n1*n2-1,n2-2))';
id_top    = (linspace(1+n2,n1*n2-n2-n2+1,n1-2))';
id_left   = (linspace(n2-1,2,n2-2))';

% the numbers correspond to tags on how to orient the forward differences at each boundary
Mask(id_top)     = 50;
Mask(id_right)   = -40;
Mask(id_bottom)  = -50;
Mask(id_left)    = 40;
Mask(n1*n2-n2+1) = +3;                                                      % bottom right corner point (+3)
Mask(n1*n2)      = -11;                                                     % top right corner point (-11)
Mask(1)          = +11;                                                     % bottom left corner point (+11)
Mask(n2)         = -3;                                                      % top left corner point (-3)

if ~isempty(bd)
    % dirichlet where specified in by the input Mask (+10)
    Mask(bd_d) = 10;
    
    % if PIV Mask and outer boundaries intersect: treat as Mask point if neumann, solve for it if dirichlet
    Mask(intersect(bd_n,[1;n1*n2-n2+1;id_top]))    = 1;
    Mask(intersect(bd_n,id_right))  = 1;
    Mask(intersect(bd_n,[n2;n1*n2;id_bottom])) = 1;
    Mask(intersect(bd_n,id_left))   = 1;
    Mask(intersect(bd_d,[1;n1*n2-n2+1;id_top]))    = 10;
    Mask(intersect(bd_d,id_right))  = 10;
    Mask(intersect(bd_d,[n2;n1*n2;id_bottom])) = 10;
    Mask(intersect(bd_d,id_left))   = 10;
end

% mask points which are not solved for
index_1 = find(Mask == 1);   

% detect the orientation of internal neumann boundary conditions

for ii = 1:size(index_1)                                       
    if index_1(ii) - n2 > 0 
        if Mask( index_1(ii) - n2 ) ~= 1 && ~any( index_1(ii) - n2 == [n1*n2;n1*n2-n2+1;id_right] )      % read the mask value to the left of this PIV mask point     
            Mask( index_1(ii) - n2 ) = Mask( index_1(ii) - n2 ) - 4;                      % remark this point                              
        end
    end
    if index_1(ii) + n2 < n1*n2+1 
        if Mask( index_1(ii) + n2 ) ~= 1 && ~any( index_1(ii) + n2 == [1;n2;id_left] )       % read the mask value to the right of this PIV mask point
            Mask( index_1(ii) + n2 ) = Mask( index_1(ii) + n2 ) + 4;                        % remark this point                         
        end 
    end
    if index_1(ii) + 1 < n1*n2+1 
        if Mask( index_1(ii) + 1 ) ~= 1 && ~any( index_1(ii) + 1 == [1;n1*n2-n2+1;id_top] )       % read the mask value to the bottom of this PIV mask point 
            Mask( index_1(ii) + 1 ) = Mask( index_1(ii) + 1 ) + 7;                            % remark this point                            
        end
    end
    if index_1(ii) - 1 > 0    
        if Mask( index_1(ii) - 1 ) ~= 1 && ~any( index_1(ii) - 1 == [n2;n1*n2;id_bottom] )         % read the mask value to the top of this PIV mask point
            Mask( index_1(ii) - 1 ) = Mask( index_1(ii) - 1) - 7;                      % remark this point                            
        end    
    end
end  

% populate groups of linear indices for treatment of each domain point
index_p40  = find(Mask == +40);                                             % location of boundary points for dpdx=-rho*DuDt B.C on left outer boundary 
index_m40  = find(Mask == -40);                                             % location of boundary points for dpdx=-rho*DuDt B.C on right outer boundary 
index_p50  = find(Mask == +50);                                             % location of boundary points for dpdy=-rho*DvDt B.C on top outer boundary
index_m50  = find(Mask == -50);                                             % location of boundary points for dpdy=-rho*DvDt B.C on bottom outer boundary
index_p4   = find(Mask == +4);                                              % location of boundary points for dpdx=-rho*DuDt B.C on left inner boundary 
index_m4   = find(Mask == -4);                                              % location of boundary points for dpdx=-rho*DuDt B.C on right inner boundary 
index_p5   = find(Mask == +7);                                              % location of boundary points for dpdy=-rho*DvDt B.C on top inner boundary
index_m5   = find(Mask == -7);                                              % location of boundary points for dpdy=-rho*DvDt B.C on bottom inner boundary
index_pp45 = find(Mask == +11 | Mask == 47 | Mask == -46);                  % location of boundary points for dpdy=-rho*DvDt and dpdx=-rho*DuDt B.C on left and top inner boundary
index_pm45 = find(Mask == -3 | Mask == 33 | Mask == 54);                    % location of boundary points for dpdy=-rho*DvDt and dpdx=-rho*DuDt B.C on left and bottom inner boundary
index_mp45 = find(Mask == +3 | Mask == -54| Mask == -33);                   % location of boundary points for dpdy=-rho*DvDt and dpdx=-rho*DuDt B.C on right and top inner boundary
index_mm45 = find(Mask == -11 | Mask == 46 | Mask == -47);                  % location of boundary points for dpdy=-rho*DvDt and dpdx=-rho*DuDt B.C on right and bottom inner boundary
index_P    = find(Mask == 0);                                               % location of internal points where Poisson source term is specified
index_D    = find(Mask == 10 | Mask == 21 | Mask == 14 | Mask == -1 | Mask ==6 );    % location where Dirichlet B.C. is applied


% matrix indices for inner domain
P = rectpulse(index_P,5);
index_iP = [P, P+repmat([-n2;-1;0;1;n2],length(index_P),1),repmat([1/dx^2; 1/dy^2; -2*(1/dx^2+1/dy^2); 1/dy^2; 1/dx^2],length(index_P),1)];


% matrix indices for inner boundaries
p4   = rectpulse(index_p4,4);
m4   = rectpulse(index_m4,4);
p5   = rectpulse(index_p5,4);
m5   = rectpulse(index_m5,4);
pp45 = rectpulse(index_pp45,3);
pm45 = rectpulse(index_pm45,3);
mp45 = rectpulse(index_mp45,3);
mm45 = rectpulse(index_mm45,3);

if isempty(p4)==1; index_ip4=[]; else; index_ip4=[p4, p4+repmat([-1;0;1;n2],length(index_p4),1), repmat([1/dy^2;-2*(1/dy^2+1/dx^2);1/dy^2; 2/dx^2],length(index_p4),1)]; end
if isempty(m4)==1; index_im4=[]; else; index_im4=[m4, m4+repmat([-n2;-1;0;1],length(index_m4),1), repmat([2/dx^2; 1/dy^2; -2*(1/dy^2+1/dx^2); 1/dy^2],length(index_m4),1)]; end
if isempty(p5)==1; index_ip5=[]; else; index_ip5=[p5, p5+repmat([-n2;0;1;n2],length(index_p5),1), repmat([1/dx^2;-2*(1/dy^2+1/dx^2);2/dy^2; 1/dx^2],length(index_p5),1)]; end
if isempty(m5)==1; index_im5=[]; else; index_im5=[m5, m5+repmat([-n2;-1;0;n2],length(index_m5),1), repmat([1/dx^2; 2/dy^2; -2*(1/dy^2+1/dx^2);1/dx^2],length(index_m5),1)]; end
if isempty(pp45)==1; index_ipp45=[]; else; index_ipp45=[pp45, pp45+repmat([0;1;n2],length(index_pp45),1), repmat([-2*(1/dy^2+1/dx^2);2/dy^2; 2/dx^2],length(index_pp45),1)]; end
if isempty(pm45)==1; index_ipm45=[]; else; index_ipm45=[pm45, pm45+repmat([-1;0;n2],length(index_pm45),1), repmat([2/dy^2;-2*(1/dy^2+1/dx^2); 2/dx^2],length(index_pm45),1)]; end
if isempty(mp45)==1; index_imp45=[]; else; index_imp45=[mp45, mp45+repmat([-n2;0;1],length(index_mp45),1), repmat([2/dx^2; -2*(1/dy^2+1/dx^2); 2/dy^2],length(index_mp45),1)]; end
if isempty(mm45)==1; index_imm45=[]; else; index_imm45=[mm45, mm45+repmat([-n2;-1;0],length(index_mm45),1), repmat([2/dx^2; 2/dy^2; -2*(1/dy^2+1/dx^2)],length(index_mm45),1)]; end

% matrix indices for outer boundaries
p40 = rectpulse(index_p40,4);
m40 = rectpulse(index_m40,4);
p50 = rectpulse(index_p50,4);
m50 = rectpulse(index_m50,4);

if isempty(p40)==1; index_ip40=[]; else; index_ip40=[p40, p40+repmat([-1;0;1;n2],length(index_p40),1), repmat([1/dy^2;-2*(1/dy^2+1/dx^2);1/dy^2; 2/dx^2],length(index_p40),1)]; end
if isempty(m40)==1; index_im40=[]; else; index_im40=[m40, m40+repmat([-n2;-1;0;1],length(index_m40),1), repmat([2/dx^2; 1/dy^2; -2*(1/dy^2+1/dx^2); 1/dy^2],length(index_m40),1)]; end                                                                      
if isempty(p50)==1; index_ip50=[]; else; index_ip50=[p50, p50+repmat([-n2;0;1;n2],length(index_p50),1), repmat([1/dx^2;-2*(1/dy^2+1/dx^2);2/dy^2; 1/dx^2],length(index_p50),1)]; end
if isempty(m50)==1; index_im50=[]; else; index_im50=[m50, m50+repmat([-n2;-1;0;n2],length(index_m50),1), repmat([1/dx^2; 2/dy^2; -2*(1/dy^2+1/dx^2);1/dx^2],length(index_m50),1)]; end

% build the sparse finite difference matrix

index_i1 = [index_1,index_1,ones(length(index_1),1)];
index_iD = [index_D,index_D,ones(length(index_D),1)];

indices=[index_iP;index_i1;index_iD;index_ip4;index_im4;index_ip5;index_im5;...
         index_ipp45; index_ipm45; index_imp45; index_imm45; ...
         index_ip40;index_im40;index_ip50;index_im50];
     
L = sparse(indices(:,1),indices(:,2),indices(:,3),dim,dim);

% if all the boundary conditions are neumann, overconstrain eqns
if isempty(index_D)
    L(n1*n2+1,index_iP(1))=1;
end

% source term
S(index_D) = -1/2*rho*(uavg(index_D).^2+vavg(index_D).^2+(u(index_D)-uavg(index_D)).^2 + (v(index_D)-vavg(index_D)).^2)  + 1/2*rho*Uinf.^2;            
S(index_1) = 0;                                                                                  
S([index_p4; index_p40]) = S([index_p4; index_p40])+(2/dx)*p_x([index_p4; index_p40]);         
S([index_m4; index_m40]) = S([index_m4; index_m40])-(2/dx)*p_x([index_m4; index_m40]);
S([index_p5; index_p50]) = S([index_p5; index_p50])+(2/dy)*p_y([index_p5; index_p50]);          
S([index_m5; index_m50]) = S([index_m5; index_m50])-(2/dy)*p_y([index_m5; index_m50]);  
S(index_pp45) = S(index_pp45)+(2/dx)*p_x(index_pp45)+(2/dy)*p_y(index_pp45); 
S(index_pm45) = S(index_pm45)+(2/dx)*p_x(index_pm45)-(2/dy)*p_y(index_pm45); 
S(index_mp45) = S(index_mp45)-(2/dx)*p_x(index_mp45)+(2/dy)*p_y(index_mp45); 
S(index_mm45) = S(index_mm45)-(2/dx)*p_x(index_mm45)-(2/dy)*p_y(index_mm45); 

S = double(S);

%% solve the matrix equation
if isempty(index_D)
   p = L\[S(:);0]; 
else
   p = L\S(:);   
end
% reshape into 2D array
p = reshape(p,n2,n1);
p(Mask==1) = nan;
end

