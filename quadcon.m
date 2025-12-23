% Georg Schildbach, 01/Dec/2025 --- Multi-Agent MPC
% Quadratic constraints
% --------------------------------------------------------------------------------------------------

function [cin,ceq] = quadcon(UXX,v0,vmax,amax,N)
    
    ceq = [];
    cin = zeros(2*N,1);
    for i = 1:N
        cin(i,1) = norm(UXX((i-1)*2+1:i*2),2) - amax;  % total acceleration
    end
    cin(1+N,1) = norm(UXX(2*N+3:2*N+4),2) - v0;  % total velocity
    for i = 2:N
        cin(i+N,1) = norm(UXX(2*N+(i-1)*4+3:2*N+(i-1)*4+4),2) - vmax;  % total velocity
    end

end
