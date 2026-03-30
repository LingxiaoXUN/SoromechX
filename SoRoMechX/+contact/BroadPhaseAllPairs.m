classdef BroadPhaseAllPairs < handle
    % CONTACT.BROADPHASEALLPAIRS
    %
    % 最简单的 broad-phase：对所有 primitive 做全对检查，
    % 通过 AABB overlap 过滤，保留候选对。
    %
    % 当前支持的几何组合：
    %   - Capsule–Capsule  （rod–rod）
    %   - Capsule–Triangle （rod–surface）
    %
    % Triangle–Triangle 暂时不生成 pair。
    %
    % 约定：
    %   - 只考虑跨物体的接触：objectA ~= objectB；
    %   - 每个 primitive 必须有 .aabb (3x2) 和 .objectId 字段。
    %
    % 可选参数：
    %   activationMargin : 在 AABB 上扩张的 margin，用于“提前激活”即将接触的对。
    %
    
    properties
        % AABB 扩张 margin（单位：米）
        %   - aabb(轴) 在比较 overlap 时会扩大 +/- activationMargin
        %   - 用于提前激活“接近接触”的 primitive 对
        activationMargin double = 1e-3;
    end

    methods
        function obj = BroadPhaseAllPairs(varargin)
            % 允许 name-value 形式配置 activationMargin
            if mod(nargin,2) ~= 0
                error('BroadPhaseAllPairs: 构造函数参数应为 name-value 对。');
            end
            for k = 1:2:nargin
                name  = varargin{k};
                value = varargin{k+1};
                switch lower(string(name))
                    case "activationmargin"
                        obj.activationMargin = double(value);
                    otherwise
                        warning('BroadPhaseAllPairs: 未知属性 %s', name);
                end
            end
        end

        function pairs = findPairs(obj, geomProxy)
            % FINDPAIRS  构建所有候选 primitive pair（capsule/capsule & capsule/triangle）
            %
            % 输入：
            %   geomProxy : contact.SceneGeometryProxy，包含：
            %               .primitives : contact.Primitive 数组
            %
            % 输出：
            %   pairs     : 结构体数组，每个元素包含：
            %                  .idA, .idB       : primitive 在 geomProxy.primitives 中索引
            %                  .objectA, .objectB
            %                  .pairType       : 'capsule-capsule' / 'capsule-triangle'
            %
            
            import contact.PrimitiveType

            prims = geomProxy.primitives;
            nP    = numel(prims);

            if nP <= 1
                pairs = struct( ...
                    'idA',    {}, ...
                    'idB',    {}, ...
                    'objectA',{}, ...
                    'objectB',{}, ...
                    'pairType',{} );
                return;
            end

            % 预分配一个粗略上限（全对组合），后面再裁剪
            maxPairs = nP * (nP - 1) / 2;
            pairs(maxPairs,1) = struct( ...
                'idA',    0, ...
                'idB',    0, ...
                'objectA',0, ...
                'objectB',0, ...
                'pairType','' );
            nPairs = 0;

            margin = obj.activationMargin;

            for i = 1:nP-1
                pA = prims(i);
                tA = pA.type;

                for j = i+1:nP
                    pB = prims(j);
                    tB = pB.type;

                    % ---- 1) 只保留支持的 primitive 组合 ----
                    isCapsCaps = (tA == PrimitiveType.Capsule && tB == PrimitiveType.Capsule);
                    isCapsTria = (tA == PrimitiveType.Capsule && tB == PrimitiveType.Triangle) || ...
                                 (tA == PrimitiveType.Triangle && tB == PrimitiveType.Capsule);

                    if ~(isCapsCaps || isCapsTria)
                        continue;
                    end

                    % ---- 2) 只考虑跨物体对（暂不做自接触）----
                    if pA.objectId == pB.objectId
                        continue;
                    end

                    % ---- 3) AABB overlap 检查 ----
                    aabbA = pA.aabb;
                    aabbB = pB.aabb;

                    if ~contact.BroadPhaseAllPairs.aabbOverlap(aabbA, aabbB, margin)
                        continue;
                    end

                    % ---- 4) 记录 pair ----
                    nPairs = nPairs + 1;
                    pairs(nPairs).idA     = i;
                    pairs(nPairs).idB     = j;
                    pairs(nPairs).objectA = pA.objectId;
                    pairs(nPairs).objectB = pB.objectId;

                    if isCapsCaps
                        pairs(nPairs).pairType = 'capsule-capsule';
                    else
                        pairs(nPairs).pairType = 'capsule-triangle';
                    end
                end
            end

            % 裁剪多余预分配
            if nPairs == 0
                pairs = struct( ...
                    'idA',    {}, ...
                    'idB',    {}, ...
                    'objectA',{}, ...
                    'objectB',{}, ...
                    'pairType',{} );
            else
                pairs = pairs(1:nPairs);
            end
        end
    end

    methods (Static)
        function flag = aabbOverlap(aabbA, aabbB, margin)
            % AABBOVERLAP  判断两个 AABB 是否有重叠（考虑 margin 膨胀）。
            %
            % aabbX: 3 x 2 矩阵：
            %   [xmin xmax;
            %    ymin ymax;
            %    zmin zmax]
            %
            % margin: 标量，扩大边界：
            %   [xmin-margin, xmax+margin] 与 [xmin'-margin, xmax'+margin] 比较
            %
            if nargin < 3
                margin = 0.0;
            end

            % x 轴
            if (aabbA(1,1) - margin) > (aabbB(1,2) + margin) || ...
               (aabbB(1,1) - margin) > (aabbA(1,2) + margin)
                flag = false;
                return;
            end

            % y 轴
            if (aabbA(2,1) - margin) > (aabbB(2,2) + margin) || ...
               (aabbB(2,1) - margin) > (aabbA(2,2) + margin)
                flag = false;
                return;
            end

            % z 轴
            if (aabbA(3,1) - margin) > (aabbB(3,2) + margin) || ...
               (aabbB(3,1) - margin) > (aabbA(3,2) + margin)
                flag = false;
                return;
            end

            flag = true;
        end
    end
end
