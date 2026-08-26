% ---------------------------------------------------------------------
%
% DLC exercise on learning functions with neural networks
%
% ---------------------------------------------------------------------

function DLCEx07_NN_Sol (varargin)
  f = @(x) max([x(1) x(2) x(1)+x(2) 0]);
  N = 50;

  if nargin > 0
    N = varargin{1};
    if nargin > 1
      warning ('only 1 argument expected, ignoring the rest');
    end
  end

  n = 2;
  M = 10;
  eta = 0.1;
  sigma_w = 0.1;

  % Neural network training
  % -------------------------------------------------------------------

  rng(1,'twister');
  f_nn = @(x,W) sum(relu(W'*x));
  W = randn(n,M);
  x = randn(n,N);
  o = zeros(N,1);
                         
  for i = 1:N
    o(i) = f(x(:,i)) + sigma_w*randn;
  end
  y = zeros(N,1);
  W_diff = 1;
                         
  while (W_diff > 1e-4)
    for i = 1:N
      y(i) = f_nn(x(:,i),W);
    end
    e = o - y;
    % Calculate the gradient term
    temp = zeros(n,M);
    for i = 1:N
      temp = temp + e(i)*x(:,i)*relu_gradient(x(:,i)'*W);
    end
    W_new = W + eta/N*temp;
    W_diff = norm(W_new - W);
    W = W_new;
  end

  % Test trained network
  % -------------------------------------------------------------------

  x1 = -1:0.1:1;
  x2 = -1:0.1:1;
  n_test = length(x1);
  [X1,X2] = meshgrid(x1,x2);
  O = zeros(n_test,n_test);
  Y = zeros(n_test,n_test);
                                            
  for i = 1:n_test
    for j = 1:n_test
      O(i,j) = f([X1(i,j);X2(i,j)]);
      Y(i,j) = f_nn([X1(i,j);X2(i,j)],W);
    end
  end
  
  figure
  surf(X1,X2,O)
  axis tight
  xlabel('x1')
  ylabel('x2')
  zlabel('f(x1,x2)')
  view(3)
  title('Surface plot of the true function')
  figure
  surf(X1,X2,Y)
  axis tight
  xlabel('x1')
  ylabel('x2')
  zlabel('f(x1,x2)')
  view(3)
  title('Surface plot of the trained network')
                                              
end

% Rectified linear unit
% ----------------------------------------------------------------------

function y = relu(x)
  y = max(0, x);
end

% Gradient of rectified linear unit
% ----------------------------------------------------------------------

function y = relu_gradient(x)
  y = x > 0;
end
