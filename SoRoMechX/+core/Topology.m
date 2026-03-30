classdef Topology
%CORE.TOPOLOGY  Graph topology for a rod network
%   E : Ne x 2 edge list, each row [i j]
%   h : 1 x Ne element lengths
%   Nn: #nodes, Ne: #elements
properties
    E
    h
    Nn
    Ne
end
methods
    function obj = Topology(E, h, Nn)
        obj.E  = E;
        obj.h  = h(:).';
        obj.Ne = size(E,1);
        if nargin < 3, obj.Nn = max(E(:)); else, obj.Nn = Nn; end
        assert(numel(obj.h)==obj.Ne, 'h length must equal #edges.');
    end
end
end
