% ---------------------------------------------------------------------
%
% DLC exercise on using Willems' Lemma for simulation
%
% ---------------------------------------------------------------------
%
%   DLCEx02_WLSimulation_Sol ()
%   DLCEx02_WLSimulation_Sol (Lp, u1)
%   DLCEx02_WLSimulation_Sol (Lp, u1, u2)
%
% ---------------------------------------------------------------------

function DLCEx02_WLSimulation_Sol (varargin)
  Lp = 80;
  u1 = @(t) cos(t);
  u2 = @(t) 0.5*sin(1.75*t);

  if (nargin > 0)
    Lp = varargin{1};
    if nargin > 1
      u1 = varargin{2};
      if nargin > 2
        u2 = varargin{3};
        if nargin > 3
          warning ('more than 3 argument given, ignoring them');
        end
      end
    end
  end


  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;
  end

  T = 0.2;
  rng (3,'twister');

  % -------------------------------------------------------------------
  % System

  J1 = 0.5;
  J2 = 1.0;
  k  = 1.2;
  d1 = 0.05;
  d2 = 0.10;

  % Model definition
  Ac = [   0     0     1      0;
           0     0     0      1;
         -k/J1  k/J1 -d1/J1   0;
          k/J2 -k/J2   0    -d2/J2 ];
  Bc = [  0      0;
          0      0;
         1/J1    0;
          0    -1/J2 ];
  Cc = [ 1 0 0 0 ;
         0 1 0 0 ];
  Dc = [ 0 0;
         0 0 ];

  sysc = ss(Ac,Bc,Cc,Dc);
  sysd = c2d(sysc, T);
  [A,B,C,~] = ssdata (sysd);

  n = size (A,1);
  m = size (B,2);
  p = size (C,1);

  % -------------------------------------------------------------------
  % Data collection

  nu      = n;
  L       = nu+Lp;
  N       = (m+1)*(L+n)-1;
  Phi_u   = 0.05;
  sigma_u = sqrt (2*pi*Phi_u);
  u_t     = sigma_u*randn (N,m);
  y_t     = lsim (sysd, u_t);

  r_H = rank (H (L+n,u_t));
  if r_H < m*(L+n)
    error ('The input is not persistently excited of order (L+n).');
  end

  % Hankel matrix and alpha
  % -------------------------------------------------------------------

  % Construct Hankel matrices for data-based simulation
  HuL  = H (L,u_t);
  HyL  = H (L,y_t);
  Hynu = HyL(1:nu*p,:);

  t = (0:T:(Lp-1)*T)';
  ub_real  = [ u1(t) u2(t) ];
  ub_col = ub_real';
  ub_col = ub_col(:);
  yb_nu = zeros(nu*p,1);
  ub = [zeros(nu*m,1); ub_col];
  alpha = pinv([HuL;Hynu])*[ub;yb_nu];

  % Calculating the output sequence
  % -------------------------------------------------------------------

  yb = HyL*alpha;
  yb = yb(nu*p+1:end);=
  yb = reshape(yb,p,[]);
  yb = yb';
  yb_real = lsim (sysd, ub_real);

  % Graphical output
  % -------------------------------------------------------------------

  figure (1)
  clf ();
  leg = cell (1,3*p);
  for j = 1:p
    hold on
    grid on
    plot (t,yb_real(:,j),'linewidth',1.5);
    plot (t,yb(:,j),'linewidth',1.5);
    plot (t,yb(:,j)-yb_real(:,j),'linewidth',1.5);
    leg{3*j-2} = ['y_{',num2str(j),'t}'];
    leg{3*j-1} = ['y_{b',num2str(j),'t}'];
    leg{3*j}   = ['y_{b',num2str(j),'t}-y_{',num2str(j),'t}'];
  end
  xlim ([t(1),t(end)]);
  xlabel ('t in s');
  ylabel ('y_t');
  title ('Output sequence y_t');
  legend (leg);

end

% ----------------------------------------------------------------------
% Hankel matrix (the internal hankel() function is not useful for 
% vector-valued signals)
%
%   H (L,z)
%
%       L: Depth of the Hankel matrix
%       z: Signal sequence as N x m matrix where
%          N: the length of the sequence
%          m: the dimension of the signal
%
%   Returns the Hankel matrix
%
% ----------------------------------------------------------------------

function Hankel = H (L,z)
  N = size (z,1);
  m = size (z,2);
  Hankel = zeros (L*m,N-L+1);

  for i = 1:N-L+1
    for j = 0:L-1
      Hankel(j*m+1:j*m+m,i) = z(i+j,:)';
    end
  end

end
