function [cl,cl_free,gamma_g,gamma_inf] = dvm_based_model(nacaseries,alpha,h_qcp,cl_ref,n)
% Modified camber-line DVM. Unit chord and freestream speed.
% Mondal, Wing in Ground Effect (2013), section 4.2, Eqs. 4.1-4.4.

if nargin < 5
    n = 100;
end
validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'})
validateattributes(alpha,{'numeric'},{'scalar','real','finite'})
validateattributes(h_qcp,{'numeric'},{'scalar','real','finite','positive'})
validateattributes(cl_ref,{'numeric'},{'scalar','real','finite'})
nacaseries = char(nacaseries);
if isempty(regexp(nacaseries,'^([1-9][1-9]|00)[0-9]{2}$','once'))
    error('Use a four-digit NACA series such as ''2212''.')
end

m = str2double(nacaseries(1))*0.01;
p = str2double(nacaseries(2))*0.1;
t = str2double(nacaseries(3:4))*0.01;

x = (1-cos(linspace(0,pi,2049)))/2;
[yc,beta] = camber(x,m,p);
yt = 5*t*(0.2969*sqrt(x)-0.1260*x-0.3516*x.^2+0.2843*x.^3-0.1036*x.^4);
y = h_qcp-(x-0.25)*sind(alpha)+yc*cosd(alpha);
if min(y-abs(yt.*cos(beta-alpha*pi/180))) <= 1e-7
    error('The section touches or crosses the ground.')
end

x = (1-cos((0:n)'*pi/n))/2;
yc = camber(x,m,p);
x_panel = 1+(x-1)*cosd(alpha)+yc*sind(alpha);
y_panel = h_qcp-(x-0.25)*sind(alpha)+yc*cosd(alpha);

dx = diff(x_panel);
dy = diff(y_panel);
s = hypot(dx,dy);
nx = -dy./s;
ny = dx./s;
x_vort = x_panel(1:n)+0.25*dx;
y_vort = y_panel(1:n)+0.25*dy;
x_coll = x_panel(1:n)+0.75*dx;
y_coll = y_panel(1:n)+0.75*dy;

x_dist = x_coll-x_vort';
y_dist = y_coll-y_vort';
G_inf = (y_dist.*nx-x_dist.*ny)./(2*pi*(x_dist.^2+y_dist.^2));
y_dist = y_coll+y_vort';
G_g = G_inf-(y_dist.*nx-x_dist.*ny)./(2*pi*(x_dist.^2+y_dist.^2));

% Fit the prescribed free-air lift with minimum normal velocity error.
R = -nx;
cl_free = 2*sum(G_inf\R);
w = G_inf' \ ones(n,1);
gamma_inf = G_inf\(R+w*((cl_ref-cl_free)/(2*(w'*w))));
gamma_g = G_g\(G_inf*gamma_inf);

% The real-vortex pair forces cancel in the sum.
x_dist = x_vort-x_vort';
y_dist = y_vort+y_vort';
u_img = -(y_dist./(2*pi*(x_dist.^2+y_dist.^2)))*gamma_g;
cl = 2*sum(gamma_g.*(1+u_img));
end

function [yc,beta] = camber(x,m,p)
q = (1-p)*ones(size(x));
q(x<p) = p;
yc = m-m*((x-p)./q).^2;
yc([1 end]) = 0;
beta = atan(2*m*(p-x)./q.^2);
end
