% Georg Schildbach, 02/May/2026
% Contingency Model-based Control (CMC)
% Bottleneck Example
% --------------------------------------------------------------------------------------------------
% Main file, uses: quadcon.m
% --------------------------------------------------------------------------------------------------
% MIT License
%
% Copyright (c) 2026 Georg Schildbach
% 
% Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
% associated documentation files (the "Software"), to deal in the Software without restriction, 
% including without limitation the rights to use, copy, modify, merge, publish, distribute, 
% sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is
% furnished to do so, subject to the following condition:
% The above copyright notice and this permission notice shall be included in all copies or 
% substantial portions of the Software.
% 
% THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
% IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
% FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
% AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
% LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
% OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
% SOFTWARE.
% --------------------------------------------------------------------------------------------------

clc
clear all
close all

% 1) Initialization --------------------------------------------------------------------------------

% 1.1) Load previous data

if 0 % load example data from file
    load("BTNdata.mat")
else

% 1.2) Basic setup

    M = 5;       % number of agents
    rho = 2;     % size (diameter) of each agent [m]
    L = 60;      % size (length) of the initial configuration [m]
    W = 1.*rho;  % size (width) of the bottleneck [m]
    T = 30;      % simulation time [s]

% 1.3) MPC

    dt = 0.2;    % sampling time [s]
    N = 12;      % prediction horizon
    vmax = 3;    % maximum total speed [m/s]
    amax = 3;    % maximum total acceleration [m/s^2]
    R = 1;       % input weight
    S = 20;      % final state weight (position)
    Q = 2;       % final state weight (velocity)

% 1.4) Initial states

    X0 = zeros(4,1,M); % initial conditions
    for m = 1:1:M
        X0(1,1,m) = L/10 + rho/2 + rho*(rand(1)-0.5);         % x coordinate
        X0(2,1,m) = L/3/(M+1)*m - L/6+ rho*(rand(1)-0.5);     % y coordinate
        X0(3,1,m) = 0;                                        % x velocity
        X0(4,1,m) = 0;                                        % y velocity
    end

% 1.5) Target states

    Tgt = zeros(4,1,M);  % target states
    for m = 1:1:M
        Tgt(1,1,m) = L*9/10 - rho/2;          % x coordinate
        Tgt(2,1,m) = L/3/(M+1)*(M-m+1) - L/6; % y coordinate
        Tgt(3,1,m) = 0;                       % x velocity
        Tgt(4,1,m) = 0;                       % y velocity
    end

% 1.6) Solver options

    options = optimoptions('fmincon','Display','off','MaxFunctionEvaluations',10000,'MaxIterations',1000);

% 1.7) Save example data to file

    save("RTPdata.mat")

end

% 2) Initialization --------------------------------------------------------------------------------

% decision vector: [U; X; X_tilde], dimensions (2*N + 4*N + 2*N)

A = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
B = [dt^2/2 0; 0 dt^2/2; dt 0; 0 dt];
Nmax = ceil(vmax/amax/dt); % maximum contingency horizon
if Nmax > N
    error('Prediction horizon must be longer than the maximum stopping distance!')
end

% 2.1) Cost function

H = zeros(8*N,8*N); 
for i = 1:N
    H(2*(i-1)+1,2*(i-1)+1) = R;
    H(2*(i-1)+2,2*(i-1)+2) = R;
end
H(2*N+4*(N-1)+1,2*N+4*(N-1)+1) = S;
H(2*N+4*(N-1)+2,2*N+4*(N-1)+2) = S;
H(2*N+4*(N-1)+3,2*N+4*(N-1)+3) = Q;
H(2*N+4*(N-1)+4,2*N+4*(N-1)+4) = Q;
H(6*N+2*(N-1)+1,6*N+2*(N-1)+1) = S;
H(6*N+2*(N-1)+2,6*N+2*(N-1)+2) = S;

f = zeros(8*N,1);  % to be adjusted for target position and velocity

% 2.2) Equality constraints

Aeq = zeros(4*N+2*Nmax,8*N);
Bbrow = zeros(4,2*N);

% Predicted states (1,...,4*N)

for i = 1:N
    Bbrow(1:4,(i-1)*2+1:i*2) = B;
    Aeq((i-1)*4+1:i*4,1:2*N) = Bbrow;
    Bbrow = A * Bbrow;
end
for i = 1:N
    Aeq((i-1)*4+1:i*4,2*N+(i-1)*4+1:2*N+i*4) = -eye(4);
end

clear Bbrow

beq = zeros(4*N+2*Nmax,1);  % to be adjusted for initial position and velocity

% 2.3) State constraints

Astat1 = zeros(10*N,8*N); 
bstat1 = zeros(10*N,1);
for i = 1:N
    Astat1(    i,2*N+(i-1)*4+1) = -1;
    Astat1(  N+i,2*N+(i-1)*4+2) = +1;
    Astat1(2*N+i,2*N+(i-1)*4+2) = -1;
    Astat1(3*N+i,2*N+(i-1)*4+1) = (L-3*W)/6;
    Astat1(3*N+i,2*N+(i-1)*4+2) = -L/3;
    Astat1(4*N+i,2*N+(i-1)*4+1) = (L-3*W)/6;
    Astat1(4*N+i,2*N+(i-1)*4+2) = +L/3;
    Astat1(5*N+i,6*N+(i-1)*2+1) = -1;
    Astat1(6*N+i,6*N+(i-1)*2+2) = +1;
    Astat1(7*N+i,6*N+(i-1)*2+2) = -1;
    Astat1(8*N+i,6*N+(i-1)*2+1) = (L-3*W)/6;
    Astat1(8*N+i,6*N+(i-1)*2+2) = -L/3;
    Astat1(9*N+i,6*N+(i-1)*2+1) = (L-3*W)/6;
    Astat1(9*N+i,6*N+(i-1)*2+2) = +L/3;
    bstat1(    i,1) = - rho/2;
    bstat1(  N+i,1) = L/6 - rho/2;
    bstat1(2*N+i,1) = L/6 - rho/2;
    bstat1(3*N+i,1) = L/18*(2*L-3*W) - sqrt((5*L^2-6*L*W+9*W^2)/36);
    bstat1(4*N+i,1) = L/18*(2*L-3*W) - sqrt((5*L^2-6*L*W+9*W^2)/36);
    bstat1(5*N+i,1) = - rho/2;
    bstat1(6*N+i,1) = L/6 - rho/2;
    bstat1(7*N+i,1) = L/6 - rho/2;
    bstat1(8*N+i,1) = L/18*(2*L-3*W) - sqrt((5*L^2-6*L*W+9*W^2)/36);
    bstat1(9*N+i,1) = L/18*(2*L-3*W) - sqrt((5*L^2-6*L*W+9*W^2)/36);
end

Astat2 = zeros(8*N,8*N); 
bstat2 = zeros(8*N,1);
for i = 1:N
    Astat2(    i,2*N+(i-1)*4+1) = +1;
    Astat2(  N+i,2*N+(i-1)*4+1) = -1;
    Astat2(2*N+i,2*N+(i-1)*4+2) = +1;
    Astat2(3*N+i,2*N+(i-1)*4+2) = -1;
    Astat2(4*N+i,6*N+(i-1)*2+1) = +1;
    Astat2(5*N+i,6*N+(i-1)*2+1) = -1;
    Astat2(6*N+i,6*N+(i-1)*2+2) = +1;
    Astat2(7*N+i,6*N+(i-1)*2+2) = -1;
    bstat2(    i,1) = L - rho/2;
    bstat2(  N+i,1) = - L*2/3 - rho/2;
    bstat2(2*N+i,1) = L/6 - rho/2;
    bstat2(3*N+i,1) = L/6 - rho/2;
    bstat2(4*N+i,1) = L - rho/2;
    bstat2(5*N+i,1) = - L*2/3 - rho/2;
    bstat2(6*N+i,1) = L/6 - rho/2;
    bstat2(7*N+i,1) = L/6 - rho/2;
end

conswitch = ones(M,1);  % switch between state constraints 1 and 2

% 2.4) Collision avoidance constraints

Ain = zeros((M-1)*N,8*N);  % for the contingency states
bin = zeros((M-1)*N,1);

% 3) Simulation ------------------------------------------------------------------------------------

% 3.1) Initialize

X = zeros(4,1+floor(T/dt),M);       % closed-loop trajectories
for m = 1:M
    X(1:4,1,m) = X0(1:4,1,m);          % insert initial states
end
Nctg = zeros(1,floor(T/dt),M);      % contingency horizons
XCx = zeros(Nmax+1,floor(T/dt),M);  % predicted contingency trajectories, x
XCy = zeros(Nmax+1,floor(T/dt),M);  % predicted contingency trajectories, y
UXX0 = zeros(8*N,1);                   % inital solution guess

for t = 1:1:floor(T/dt)

    % 3.2) Contingency predictions
     
    for m = 1:M
        
        % Contingency horizon

        Nctg(1,t,m) = ceil(norm(X(3:4,t,m),2)/amax/dt); 
        if Nctg(1,t,m) > Nmax
            Nctg(1,t,m) = Nmax;  % to avoid rounding errors
        end

        % Agent predictions

        XCx(1,t,m) = X(1,t,m);
        XCy(1,t,m) = X(2,t,m);
        vx = X(3,t,m);
        vy = X(4,t,m);
        ax = - 1/Nctg(1,t,m)/dt * X(3,t,m);
        ay = - 1/Nctg(1,t,m)/dt * X(4,t,m);
        for i = 1:Nctg(1,t,m)
            XCx(i+1,t,m) = XCx(i,t,m) + vx*dt + 0.5*ax*dt^2;
            XCy(i+1,t,m) = XCy(i,t,m) + vy*dt + 0.5*ay*dt^2;
            vx = vx + ax*dt;
            vy = vy + ay*dt;
            UXX0((i-1)*2+1,1) = ax;  % nominal acceleration x
            UXX0((i-1)*2+2,1) = ay;  % nominal acceleration y
            UXX0(2*N+(i-1)*4+1,1) = XCx(i+1,t,m);  % nominal position x
            UXX0(2*N+(i-1)*4+2,1) = XCy(i+1,t,m);  % nominal position y
            UXX0(2*N+(i-1)*4+3,1) = vx;  % nominal velocity x
            UXX0(2*N+(i-1)*4+4,1) = vy;  % nominal velocity y
            UXX0(6*N+(i-1)*2+1,1) = XCx(i+1,t,m);  % contingency position x
            UXX0(6*N+(i-1)*2+2,1) = XCy(i+1,t,m);  % contingency position y
        end
        for i = Nctg(1,t,m)+1:Nmax
            XCx(i+1,t,m) = XCx(i,t,m);
            XCy(i+1,t,m) = XCy(i,t,m);
            UXX0((i-1)*2+1,1) = 0;  % acceleration x
            UXX0((i-1)*2+2,1) = 0;  % acceleration y
            UXX0(2*N+(i-1)*4+1,1) = XCx(i+1,t,m);  % position x
            UXX0(2*N+(i-1)*4+2,1) = XCy(i+1,t,m);  % position y
            UXX0(2*N+(i-1)*4+3,1) = 0;  % velocity x
            UXX0(2*N+(i-1)*4+4,1) = 0;  % velocity y
            UXX0(6*N+(i-1)*2+1,1) = XCx(i+1,t,m);  % position x
            UXX0(6*N+(i-1)*2+2,1) = XCy(i+1,t,m);  % position y
        end

        clear vx vy ax ay

    end

    for m = 1:M

        % 3.3) Set up collision avoidance constraints (1,...,(M-1)*N)
    
        agcount = 0;
        for j = 1:M
            if j ~= m
                agcount = agcount + 1;
                for i = 1:Nmax
                    x = [XCx(i+1,t,j)-XCx(i+1,t,m) ; XCy(i+1,t,j)-XCy(i+1,t,m)];  % vector pointing from m to j
                    dx = norm(x,2);  % distance between agent j and m
                    dx = (dx - rho)/2;
                    rx = ((dx / norm(x,2)) * x) + [XCx(i+1,t,m);XCy(i+1,t,m)];
                    x = x / norm(x,2);
                    Ain((agcount-1)*N+i,6*N+(i-1)*2+1:6*N+(i-1)*2+2) = x';
                    bin((agcount-1)*N+i,1) = x'*rx;
                end
                for i = Nmax+1:N
                    Ain((agcount-1)*N+i,6*N+(i-1)*2+1:6*N+(i-1)*2+2) = Ain((agcount-1)*N+(i-1),6*N+(i-2)*2+1:6*N+(i-2)*2+2);
                    bin((agcount-1)*N+i,1) = bin((agcount-1)*N+i-1,1);
                end
            end
        end

        % 3.4) Set up cost function
        
        alpha = min([1;1/norm(X(1:2,t,m)-Tgt(1:2,1,m),2)]);
        H(2*N+4*(N-1)+1,2*N+4*(N-1)+1) = alpha*S;
        H(2*N+4*(N-1)+2,2*N+4*(N-1)+2) = alpha*S;
        H(2*N+4*(N-1)+3,2*N+4*(N-1)+3) = alpha*Q;
        H(2*N+4*(N-1)+4,2*N+4*(N-1)+4) = alpha*Q;
        H(6*N+2*(N-1)+1,6*N+2*(N-1)+1) = alpha*S;
        H(6*N+2*(N-1)+2,6*N+2*(N-1)+2) = alpha*S;
        f(2*N+4*(N-1)+1:2*N+4*(N-1)+2,1) = -alpha*S*Tgt(1:2,1,m);
        f(6*N+2*(N-1)+1:6*N+2*(N-1)+2,1) = -alpha*S*Tgt(1:2,1,m);
        beta = 0*max([0,norm(X(1:2,t,m)-Tgt(1:2,1,m),2)-1]);
        for i = 1:N
            f(2*N+4*(i-1)+3:2*N+4*(i-1)+4,1) = beta*(X(1:2,t,m)-Tgt(1:2,1,m));
        end
        f(2*N+4*(N-1)+3:2*N+4*(N-1)+4,1) = f(2*N+4*(N-1)+3:2*N+4*(N-1)+4,1) - alpha*Q*Tgt(3:4,1,m);
        objfun = @(UXX)0.5*UXX'*H*UXX+f'*UXX;

        % 3.5) Set up dynamic constraints (1,...,4*N)

        AC = A;
        for i = 1:N
            beq((i-1)*4+1:i*4,1) = -AC*X(1:4,t,m);
            AC = AC * A;
        end
        clear AC
        
        Nstop = min([Nctg(1,t,m)+1;Nmax]);

        while Nstop >= max([Nctg(1,t,m)-1;0]);

            % 3.6) Set up contingency dynamic constraints (4*N+1,...,4*N+2*Nmax)
            
            p = 0.5*dt^2;
            v = dt;
            a = -1/Nstop;
            for i = 1:Nstop
                p = p + v*dt + 0.5*a*dt^2;
                v = v + a*dt;
                Aeq(4*N+(i-1)*2+1,6*N+(i-1)*2+1) = -1;
                Aeq(4*N+(i-1)*2+2,6*N+(i-1)*2+2) = -1; 
                Aeq(4*N+(i-1)*2+1,1) = p;
                Aeq(4*N+(i-1)*2+2,2) = p;
            end
    
            vx = X(3,t,m);
            vy = X(4,t,m);
            beq(4*N+1,1) = - X(1,t,m) - 2*dt*vx + 0.5*X(3,t,m)/Nstop*dt;
            beq(4*N+2,1) = - X(2,t,m) - 2*dt*vy + 0.5*X(4,t,m)/Nstop*dt;
            for i = 2:Nstop
                beq(4*N+(i-1)*2+1,1) = beq(4*N+(i-2)*2+1,1) - dt*vx + 0.5*X(3,t,m)/Nstop*dt;
                beq(4*N+(i-1)*2+2,1) = beq(4*N+(i-2)*2+2,1) - dt*vy + 0.5*X(4,t,m)/Nstop*dt;
                vx = vx - X(3,t,m)/Nstop;
                vy = vy - X(4,t,m)/Nstop;
            end
    
            clear p v a vx vy
    
            % 3.7) Solve FTOCP

            v0 = min([vmax;Nstop*amax*dt]);
            qc = @(UXX)quadcon(UXX,v0,vmax,amax,N);
            if conswitch(m,1) == 1
                [UXX,J_opt,exitflag] = fmincon(objfun,UXX0,[Astat1;Ain],[bstat1;bin],Aeq(1:4*N+2*Nstop,:),beq(1:4*N+2*Nstop,:),[],[],qc,options);
            else
                [UXX,J_opt,exitflag] = fmincon(objfun,UXX0,[Astat2;Ain],[bstat2;bin],Aeq(1:4*N+2*Nstop,:),beq(1:4*N+2*Nstop,:),[],[],qc,options);
            end
            if exitflag == -2  % FTOCP is infeasible
                if Nstop == Nctg(1,t,m)-1
                   error('No feasible solution found!!!')
                else
                    Nstop = Nstop - 1;
                end
            else
                if norm(X(3:4,t,m)+UXX(1:2,1)*dt,2)/amax/dt < Nstop-1
                    if Nstop == Nctg(1,t,m)-1
                        error('No feasible solution found!!!')
                    else
                        Nstop = Nstop - 1;
                    end
                else
                    U_opt = UXX(1:2*N,1);
                    X_opt = UXX(2*N+1:6*N,1);
                    Xct_opt = UXX(6*N+1:8*N,1);
                    X(1:4,t+1,m) = A*X(1:4,t,m) + B*U_opt(1:2,1);
                    break
                end
            end
        end

        if X(1,t+1,m) >= 2*L/3
            conswitch(m,1) = 2;
        end

    end
end

clear v0 x dx rx agcount alpha beta Nstop conswitch
clear Ain bin Astat1 bstat1 Astat2 bstat2 Aeq beq H f
clear UXX UXX0 J_opt exitflag objfun options qc

% 4) Output: Figure --------------------------------------------------------------------------------

% 4.1) Basic formatting

AgtCol = zeros(M,3);
for m = 1:M
    switch m
        case 1
            AgtCol(m,1:3) = [204 24 24]/255; % red
        case 2
            AgtCol(m,1:3) = [10 20 204]/255; % blue
        case 3
            AgtCol(m,1:3) = [0 130 37]/255; % green
        case 4
            AgtCol(m,1:3) = [73 0 148]/255; % purple
        case 5
            AgtCol(m,1:3) = [255 206 0]/255; % yellow
        case 6
            AgtCol(m,1:3) = [160 160 160]/255; % gray
        otherwise
            AgtCol(m,1:3) = [rand(1), rand(1), rand(1)];
    end
end
plotopt.linestyle = '-';
plotopt.linewidth = 1;
plotopt.marker = '.';
plotopt.markersize = 0.1;

% 4.2) Plot closed-loop trajectories

if 1

    x_min = -L/2*0.05;
    x_max = +L+L/2*0.05;
    y_min = -L/6-L/2*0.05;
    y_max = +L/6+L/2*0.05;
    
    figure()
    hold on
    axis equal
    xlabel('x [m]')
    ylabel('y [m]')
    xlim([x_min x_max]);
    ylim([y_min y_max]);
    fill([x_min x_max x_max x_min x_min 0 0 +L/3 +2*L/3 +2*L/3 L L +2*L/3 +2*L/3 +L/3 x_min],[y_min y_min y_max y_max -L/6 -L/6 +L/6 +L/6 W/2 +L/6 +L/6 -L/6 -L/6 -W/2 -L/6 -L/6],[0 0 0],'EdgeColor',[0 0 0]);
    title('closed-loop trajectories')
    for m = 1:M
        plotspec = plotopt;
        plotspec.color = AgtCol(m,1:3) + 0.8*([1 1 1]-AgtCol(m,1:3));
        plotspec.markeredgecolor = AgtCol(m,1:3) + 0.8*([1 1 1]-AgtCol(m,1:3));
        plotspec.markerfacecolor = AgtCol(m,1:3) + 0.8*([1 1 1]-AgtCol(m,1:3));
        plot(X(1,1:floor(T/dt)+1,m),X(2,1:floor(T/dt)+1,m),plotspec);
        plotspec.marker = 'none';
        plotspec.markerfacecolor = [1 1 1];
        plot(X(1,1,m)+rho/10*cos(linspace(0,2*pi,48)),X(2,1,m)+rho/10*sin(linspace(0,2*pi,48)),plotspec);
    end
    for m = 1:M
        plotagt = plotopt;
        plotagt.marker = 'x';
        plotagt.markersize = 8;
        plotagt.color = AgtCol(m,1:3);
        plotagt.markeredgecolor = AgtCol(m,1:3);
        plotagt.markerfacecolor = AgtCol(m,1:3);
        plot(Tgt(1,1,m),Tgt(2,1,m),plotagt);
        plotagt.marker = 'none';
        plot(X(1,floor(T/dt)+1,m)+rho/2*cos(linspace(0,2*pi,48)),X(2,floor(T/dt)+1,m)+rho/2*sin(linspace(0,2*pi,48)),plotagt);
    end
    
    clear plotopt plotspec plotagt

end

% 4.3) Compute Mutual Distances

Dist = zeros(M*(M-1)/2,floor(T/dt)+1);

k = 0;
for m = 1:M
    for j = m+1:M
        k = k + 1;
        Dist(k,:) = vecnorm(X(1:2,:,j)-X(1:2,:,m));
    end
end

% 5) Output: Video ---------------------------------------------------------------------------------

if 1

    % 5.1) Initialize the Figure
    
    x_min = -L/2*0.05;
    x_max = +L+L/2*0.05;
    y_min = -L/6-L/2*0.05;
    y_max = +L/6+L/2*0.05;
    Fig = figure();
    xlabel('x [m]')
    ylabel('y [m]')
    xlim([x_min x_max]);
    ylim([y_min y_max]);
    plotopt.linestyle = '-';
    plotopt.linewidth = 2;
    plotopt.marker = '.';
    plotopt.markersize = 0.1;
    plotcon.linestyle = '-';
    plotcon.linewidth = 1;
    plotcon.marker = 'none';
    plotcon.color = [0.8 0.8 0.8];
    
    % 5.2) Set Up the Video Structure
    
    numberOfFrames = floor(T/dt);
    t = 1:1:floor(T/dt);
    vidHeight = 1024;
    vidWidth = 1024;
    allTheFrames = cell(numberOfFrames,1);  % preallocate movie with all the frames (array of structures)
    allTheFrames(:) = {zeros(vidHeight, vidWidth, 3, 'uint8')};
    allTheColorMaps = cell(numberOfFrames,1); % get a cell array with all the colormaps
    allTheColorMaps(:) = {zeros(256, 3)};
    myMovie = struct('cdata',allTheFrames,'colormap',allTheColorMaps); % combine both (array of structures)
    set(gcf,'renderer','zbuffer');
    
    % 5.3) Generate the video

    for t = 1:1:floor(T/dt)
        set(gcf, 'Units', 'inches', 'Position', [0, 0, 12, 12]); % resize the figure
        for m = 1:M
            % agent trajectories
            plotspec = plotopt;
            plotspec.color = AgtCol(m,1:3) + 0.8*([1 1 1]-AgtCol(m,1:3));
            plotspec.markeredgecolor = AgtCol(m,1:3) + 0.8*([1 1 1]-AgtCol(m,1:3));
            plotspec.markerfacecolor = AgtCol(m,1:3) + 0.8*([1 1 1]-AgtCol(m,1:3));
            xlim([x_min x_max]);
            ylim([y_min y_max]);
            axis equal
            plot(X(1,1:t,m),X(2,1:t,m),plotspec);
            hold on
            % initial conditions
            plotspec.marker = 'o';
            plotspec.markersize = 6;
            plotspec.markerfacecolor = [1 1 1];
            plot(X0(1,1,m),X0(2,1,m),plotspec);
            % agent contingency predictions
            plotspec.markersize = 2;
            plotspec.color = AgtCol(m,1:3);
            plotspec.markeredgecolor = AgtCol(m,1:3);
            plotspec.markerfacecolor = AgtCol(m,1:3);
            plot(XCx(1:Nctg(1,t,m)+1,t,m),XCy(1:Nctg(1,t,m)+1,t,m),plotspec);
            % collision avoidance constraints
            if 0
                for k = 1:M
                    if k ~= m
                        x = [XCx(2,t,k)-XCx(2,t,m) ; XCy(2,t,k)-XCy(2,t,m)];  % vector pointing from m to k
                        dx = norm(x,2);  % distance between agent k and m
                        dx = (dx - rho)/2;
                        rx = ((dx / norm(x,2)) * x) + [XCx(2,t,m);XCy(2,t,m)];
                        x = x / norm(x,2);
                        dx = [x(2,1);-x(1,1)];
                        Cplot = [rx+max([x_max-x_min;y_max-y_min])*dx,rx-max([x_max-x_min;y_max-y_min])*dx];
                        plot(Cplot(1,:),Cplot(2,:),plotcon);
                    end
                end
            end
        end
        for m = 1:M
            plotagt = plotopt;
            plotagt.color = AgtCol(m,1:3);
            plotagt.markeredgecolor = AgtCol(m,1:3);
            plotagt.markerfacecolor = AgtCol(m,1:3);
            plotagt.marker = 'none';
            plot(X(1,t,m)+rho/2*cos(linspace(0,2*pi,48)),X(2,t,m)+rho/2*sin(linspace(0,2*pi,48)),plotagt);
            plotagt.marker = 'x';
            plotagt.markersize = 8;
            plot(Tgt(1,1,m),Tgt(2,1,m),plotagt);
        end
	    caption = sprintf('Time = %.1f s', t*dt);
	    title(caption, 'FontSize', 15);
        xlabel('x [m]')
        ylabel('y [m]')
        xlim([x_min x_max]);
        ylim([y_min y_max]);
        fill([x_min x_max x_max x_min x_min 0 0 +L/3 +2*L/3 +2*L/3 L L +2*L/3 +2*L/3 +L/3 x_min],[y_min y_min y_max y_max -L/6 -L/6 +L/6 +L/6 W/2 +L/6 +L/6 -L/6 -L/6 -W/2 -L/6 -L/6],[0 0 0],'EdgeColor',[0 0 0]);
        hold off
	    drawnow;
	    thisFrame = getframe(Fig);
	    myMovie(t) = thisFrame;  % add this fram to the movie
    end
    
    % 5.4) Replay the Video?
    
    message = sprintf('Done creating the video\nDo you want to play it?');
    button = questdlg(message, 'Continue?', 'Yes', 'No', 'Yes');
    drawnow;	% refresh screen to get rid of dialog box remnants
    close(Fig);
    if strcmpi(button,'Yes')
	    Fig = figure;
        set(gcf, 'Units', 'inches', 'Position', [1, 1, 15, 15]); % resize the figure
	    title('Playing the video we created', 'FontSize', 15);
	    axis off;  % get rid of extra set of axes that it makes for some reason
	    movie(myMovie);	% play the movie
	    close(Fig);
    end
    
    % 5.5) Save the Video?
    
    promptMessage = sprintf('Do you want to save the video to disk?');
    titleBarCaption = 'Continue?';
    button = questdlg(promptMessage, titleBarCaption, 'Yes', 'No', 'Yes');
    if strcmpi(button, 'yes')
	    startingFolder = pwd;
	    defaultFileName = {'*.avi';'*.mp4';'*.mj2'}; %fullfile(startingFolder, '*.avi');
	    [baseFileName, folder] = uiputfile(defaultFileName, 'Specify a file');
	    if baseFileName == 0
		    return;
	    end
	    fullFileName = fullfile(folder, baseFileName);
	    [folder, baseFileName, ext] = fileparts(fullFileName);
	    switch lower(ext)
		    case '.jp2'
			    profile = 'Archival';
		    case '.mp4'
			    profile = 'MPEG-4';
            otherwise
			    profile = 'Uncompressed AVI';
	    end
	    writerObj = VideoWriter(fullFileName, profile);
	    open(writerObj);
	    numberOfFrames = length(myMovie);
	    for frameNumber = 1 : numberOfFrames 
	       writeVideo(writerObj, myMovie(frameNumber));
	    end
	    close(writerObj);
	    cd(folder);
	    filebrowser;
	    message = sprintf('Done saving the video file!', fullFileName);
	    uiwait(helpdlg(message));
    end
    
    clear AgtCol plotopt plotspec plotagt plotcon 
    clear x_min x_max y_min y_max 
    clear Fig allTheColorMaps allTheFrames numberOfFrames vidHeight vidWidth thisFrame frameNumber
    clear x dx rx agcount Cplot
    clear baseFileName defaultFileName fullFileName startingFolder
    clear button caption message promptMessage titleBarCaption writerObj
    clear myMovie

end

clear i j k m t














