function A = build_poisson_A_BC(BC)
% BC = 0 : interior / normal Poisson node
% BC = 1 : Dirichlet node, phi = given value
% BC = 2 : zero-gradient Neumann node, only allowed on outer boundary
%
% Output:
%   A for A*phi = b
%
% Unknown ordering uses MATLAB column-major linear indexing:
%   p = sub2ind([Ny,Nx], i, j)

[Ny, Nx] = size(BC);
N = Ny * Nx;
I = zeros(5*N,1);
J = zeros(5*N,1);
V = zeros(5*N,1);
k = 0;
for j = 1:Nx
    for i = 1:Ny
        p = sub2ind([Ny,Nx], i, j);
        switch BC(i,j)
            case 0
                if i == 1 || i == Ny || j == 1 || j == Nx
                    error('BC=0 cannot appear on outer boundary.');
                end
                % negative Laplacian:
                % 4*phi(i,j) - neighbors
                k = k + 1; I(k)=p; J(k)=p; V(k)= 4;
                q = sub2ind([Ny,Nx], i-1, j);
                k = k + 1; I(k)=p; J(k)=q; V(k)=-1;
                q = sub2ind([Ny,Nx], i+1, j);
                k = k + 1; I(k)=p; J(k)=q; V(k)=-1;
                q = sub2ind([Ny,Nx], i, j-1);
                k = k + 1; I(k)=p; J(k)=q; V(k)=-1;
                q = sub2ind([Ny,Nx], i, j+1);
                k = k + 1; I(k)=p; J(k)=q; V(k)=-1;
            case 1
                % Dirichlet: phi(p) = b(p)
                k = k + 1; I(k)=p; J(k)=p; V(k)=1;
            case 2
                % Neumann: phi_boundary - phi_inside = 0
                inside = [];
                if i == 1
                    inside(end+1) = sub2ind([Ny,Nx], i+1, j);
                elseif i == Ny
                    inside(end+1) = sub2ind([Ny,Nx], i-1, j);
                end
                if j == 1
                    inside(end+1) = sub2ind([Ny,Nx], i, j+1);
                elseif j == Nx
                    inside(end+1) = sub2ind([Ny,Nx], i, j-1);
                end
                if isempty(inside)
                    error('BC=2 must only appear on outer boundary.');
                end
                % For side:   phi_b - phi_inside = 0
                % For corner: phi_b - average(two inside neighbors) = 0
                k = k + 1; I(k)=p; J(k)=p; V(k)=1;
                w = -1 / numel(inside);
                for q = inside
                    k = k + 1; I(k)=p; J(k)=q; V(k)=w;
                end
            otherwise
                error('BC must contain only 0, 1, or 2.');
        end
    end
end
A = sparse(I(1:k), J(1:k), V(1:k), N, N);
end
