% This script provides a procedure that allows to compute the boundary integral equations by numerical quadratures.
% The methodology is based on the obtain of the weights of the quadrature rules by the solution of an underdetermined
% system of equations in the minimum norm sense.
%
% v13: includes kernels of order 1/r^3 (integralcase=4).

%% Inputs
% ElementType=options;
% options:
% 'cheby1'                       % Chebyshev first kind (interior nodes)
% 'cheby2'                       % Chebyshev second kind
% 'lgl'                          % LGL integration points
% 'equi'                         % equidistant nodes
% ElementOrder=Integer;          % Element order
% iNode=Integer;                 % Collocation point
% Integrand
% options:
% f0= @(Xi) 1;                   % integralcase=0
% Singular functions
% f1= @(Xi) log(abs(Xi_p-Xi));   % integralcase=1
% f2 =@(Xi) 1./(Xi_p-Xi);        % integralcase=2
% f3 =@(Xi) 1./(Xi_p-Xi).^2;     % integralcase=3
% f4 =@(Xi) 1./(Xi_p-Xi).^3;     % integralcase=4
%% Outputs
% ElementOrder                   % Element order
% ElementType                    % Element type
% ElementNodes                   % Nodal locations at natural coordinates
% TotalElementNodes              % Number of nodes
% ControlPoints                  % Control points used to define the Lagrange polynomial
% IntegrationPoints              % Integration points of the quadrature rules [nQ*TotalElementNodes x 1]
% IntegrationWeights             % Integration weights of the quadrature rules [nQ*TotalElementNodes x TotalElementNodes]
% IntegrationMoments             % Generalised moments [5*TotalElementNodes x TotalElementNodes]
%% Syntax
% Element=QueenQuad_v13(ElementOrder,ElementType);
%
%% Author Info
% Rocio Velazquez, Antonio Romero, Jose Dominguez, Antonio Tadeu, Pedro Galvin - Universidad de Sevilla (Spain), ITECONS (Portugal) - last modified 11/10/2026
%
%% References
% R. Velazquez-Mata, A. Romero, J. Dominguez, A. Tadeu, P. Galvin,
% A novel high-performance quadrature rule for BEM formulations,
% Engineering Analysis with Boundary Elements, vol. 140, 2022; 607-617. 
% http://dx.doi.org/j.enganabound.2022.04.036

% A. Romero, R. Velazquez-Mata, A. Tadeu, P. Galvin,
% A unified BEM approach for complex and degenerate geometries based on the Burton-Miller method,
% Engineering Analysis with Boundary Elements, vol. 182, 2026; 106558,
% https://doi.org/10.1016/j.enganabound.2025.106558

%
% You can download the QUEEN 1.3 source file (October 11th 2026) here:
% https://personal.us.es/pedrogalvin/queen.en.html

%% -------------------------------------

% Example
close all
ElementOrder=6;
ElementType='cheby1';
obj=QueenQuad_v13(ElementOrder,ElementType);
integralcase=4;

% Collocation point
iNode=3;

%%
% Natural coordinates of the collocation point
Xi_p=obj.ElementNodes(iNode);

% Integrand
% Reference
% http://dx.doi.org/j.enganabound.2022.04.036
f0= @(Xi) 1;                   %integralcase=0
% Singular functions
f1= @(Xi) log(abs(Xi_p-Xi));   %integralcase=1
f2 =@(Xi) 1./(Xi_p-Xi);        %integralcase=2
% Reference
% https://doi.org/10.1016/j.enganabound.2025.106558
f3 =@(Xi) 1./(Xi_p-Xi).^2;     %integralcase=3
% Reference
f4 =@(Xi) 1./(Xi_p-Xi).^3;     %integralcase=4

if integralcase==0
    Fun=@(Xi) bsxfun(@times,obj.ShapeFunction(obj,Xi),f0(Xi));
elseif integralcase==1
    Fun=@(Xi) bsxfun(@times,obj.ShapeFunction(obj,Xi),f1(Xi));
elseif integralcase==2
    Fun=@(Xi) bsxfun(@times,obj.ShapeFunction(obj,Xi),f2(Xi));
elseif integralcase==3
    Fun=@(Xi) bsxfun(@times,obj.ShapeFunction(obj,Xi),f3(Xi));
elseif integralcase==4
    Fun=@(Xi) bsxfun(@times,obj.ShapeFunction(obj,Xi),f4(Xi));
else
    error('integralcase variable should be 0, 1, 2, 3 or 4')
end

% Plot Shape Functions and Integrands
Xi=-1:1e-3:1;
figure(1)
box on
hold on
plot(Xi,obj.ShapeFunction(obj,Xi))
ylim([-0.5 1.5])
xlabel('$\xi$','Interpreter','latex')
ylabel('$\phi$','Interpreter','latex')
set(gca,'YScale','lin','YMinorTick','off','TickLabelInterpreter','latex')

figure(2)
box on
hold on
plot(Xi,Fun(Xi))
xlabel('$\xi$','Interpreter','latex')
ylabel('$\psi$','Interpreter','latex')
set(gca,'YScale','lin','YMinorTick','off','TickLabelInterpreter','latex')
if integralcase==0
    ylim([-0.5 1.5])
elseif integralcase==1
    ylim([-2 1])
elseif integralcase==2
    ylim([-10 10])
elseif integralcase==3
    ylim([-1 100])
elseif integralcase==4
    ylim([-500 500])
end

% Integral computed by QueenQuad
tic;
Int_Q=Fun(obj.IntegrationPoints')*obj.IntegrationWeights(:,iNode);
elapsedTime = toc;
fprintf('Elapsed time (QueenQuad) %d seconds\n',elapsedTime)

% Exact value by moments
Int_M=obj.ControlPoints*obj.IntegrationMoments((1:obj.ElementOrder+1)+integralcase*(obj.ElementOrder+1),iNode);

% Integral computed by built-in integral function
tic;
Int_I=integral(Fun,-1,1,'ArrayValued',true);
elapsedTime = toc;
fprintf('Elapsed time (integral) %d seconds\n',elapsedTime)

% Results
for iorder=1:obj.ElementOrder+1
    fprintf('Shape function %d x Singular function. Singularity at node %d\n',iorder,iNode)
    fprintf('%s *** %s *** %s \n','Exact value','Queen','Integral')
    fprintf('%f *** %f *** %f \r\n',[Int_M(iorder);Int_Q(iorder);Int_I(iorder)])
end

%% Check with a non-polynomial density (integralcase 1-4)
% Reference: Taylor terms of g at Xi_p are subtracted, their finite parts
% are evaluated in closed form and the bounded remainder with quadgk.
if integralcase>=1 && integralcase<=4
    g  =@(x) exp(x).*cos(2*x);
    g1 =@(x) exp(x).*(cos(2*x)-2*sin(2*x));     % g'
    g2 =@(x) exp(x).*(-3*cos(2*x)-4*sin(2*x));  % g''
    r  =@(x) Xi_p-x;
    G0=g(Xi_p); G1=g1(Xi_p); G2=g2(Xi_p);

    % Waypoint at the singular point (only if interior)
    if abs(Xi_p)<1
        opts={'Waypoints',Xi_p};
    else
        opts={};
    end

    switch integralcase
        case 1  % log r: weakly singular, integrable directly
            Ref=quadgk(@(x) g(x).*log(abs(r(x))),-1,1,opts{:});
            fk=f1;
        case 2  % 1/r: Cauchy principal value
            Ref=G0*QueenQuad_v13.FinitePart2a(Xi_p) + ...
                quadgk(@(x) (g(x)-G0)./r(x),-1,1,opts{:});
            fk=f2;
        case 3  % 1/r^2: Hadamard finite part
            Ref=G0*QueenQuad_v13.FinitePart2b(Xi_p) ...
                -G1*QueenQuad_v13.FinitePart2a(Xi_p) + ...
                quadgk(@(x) (g(x)-G0+G1*r(x))./r(x).^2,-1,1,opts{:});
            fk=f3;
        case 4  % 1/r^3: Hadamard finite part
            Ref=G0*QueenQuad_v13.FinitePart2c(Xi_p) ...
                -G1*QueenQuad_v13.FinitePart2b(Xi_p) ...
                +0.5*G2*QueenQuad_v13.FinitePart2a(Xi_p) + ...
                quadgk(@(x) (g(x)-G0+G1*r(x)-0.5*G2*r(x).^2)./r(x).^3,-1,1,opts{:});
            fk=f4;
    end

    Xq=obj.IntegrationPoints;
    Num=(g(Xq).*fk(Xq))'*obj.IntegrationWeights(:,iNode);
    fprintf('Non-polynomial density (case %d): reference %.10f *** Queen %.10f\n',...
        integralcase,Ref,Num)
    fprintf('   abs. error %.2e *** rel. error %.2e\n',abs(Num-Ref),abs(Num-Ref)/abs(Ref))
end