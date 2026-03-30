classdef ContactPenaltyAssembler
    % CONTACT.CONTACTPENALTYASSEMBLER
    %
    % 将接触几何 (ContactPoint) 转换为“每个物体若干节点上的世界系罚函数法向力”。
    %
    % 使用方式：
    %   nodeForces = contact.ContactPenaltyAssembler.assembleNodeForces( ...
    %                    geomProxy, contacts, kN);
    %
    % 输出 nodeForces 为 struct 数组，每个元素：
    %   nodeForces(i).objectId  : SceneObject 索引（1-based）
    %   nodeForces(i).nodeIds   : 1xNk，本 object 内局部节点号
    %   nodeForces(i).fWorld    : 3xNk，对应节点上的世界系力向量（已累加所有接触贡献）
    %
    % 注意：这里只处理“法向罚力”，不含摩擦，不算雅可比。
    
    methods (Static)
        function nodeForces = assembleNodeForces(geomProxy, contacts, kN)
            prims = geomProxy.primitives;
            
            % 按 objectId 聚合：Key = objectId, Value = struct(ids, f)
            objMap = containers.Map('KeyType','double','ValueType','any');
            
            for k = 1:numel(contacts)
                c = contacts(k);
                if c.depth <= 0
                    continue;   % 没有穿透，不施加罚力
                end
                
                n = c.normal(:);           % 3x1，A->B
                if norm(n) < 1e-12
                    continue;
                end
                
                fn = kN * c.depth;        % 标量罚力大小
                
                % 约定：n 从 A 指向 B
                % ⇒  A 上的力  = -fn * n（把 A 推离 B）
                %    B 上的力  = +fn * n
                fA = -fn * n;
                fB =  fn * n;
                
                % === A 侧 ===
                primA   = prims(c.primA);
                nodesA  = primA.tag.nodeIds(:);   % 2x1，本 object 内局部节点号
                sA      = 0.5;
                if isfield(c.featureA, 's') && ~isempty(c.featureA.s)
                    sA = c.featureA.s;
                end
                wA = [1-sA; sA];                  % [N1; N2]
                
                objMap = contact.ContactPenaltyAssembler.accumulateNodeForces( ...
                    objMap, c.objectA, nodesA, wA, fA);
                
                % === B 侧 ===
                primB   = prims(c.primB);
                nodesB  = primB.tag.nodeIds(:);
                sB      = 0.5;
                if isfield(c.featureB, 's') && ~isempty(c.featureB.s)
                    sB = c.featureB.s;
                end
                wB = [1-sB; sB];
                
                objMap = contact.ContactPenaltyAssembler.accumulateNodeForces( ...
                    objMap, c.objectB, nodesB, wB, fB);
            end
            
            % Map → struct 数组
            keys = objMap.keys;
            nodeForces = struct('objectId', {}, 'nodeIds', {}, 'fWorld', {});
            for i = 1:numel(keys)
                oid    = keys{i};
                nodeMap = objMap(oid);       % .ids, .f (3xNk)
                
                [idsSorted, idx] = sort(nodeMap.ids);
                fSorted = nodeMap.f(:, idx);
                
                nodeForces(end+1) = struct( ... %#ok<AGROW>
                    'objectId', oid, ...
                    'nodeIds',  idsSorted, ...
                    'fWorld',   fSorted );
            end
        end
    end
    
    methods (Static, Access = private)
        function objMap = accumulateNodeForces(objMap, objectId, nodeIds, weights, fContact)
            % 对 objectId 的两个端点节点累加罚力（线性形函数权重）
            
            if ~isKey(objMap, objectId)
                nodeMap.ids = [];
                nodeMap.f   = zeros(3,0);
            else
                nodeMap = objMap(objectId);
            end
            
            for i = 1:numel(nodeIds)
                nid = nodeIds(i);
                w   = weights(i);
                fNode = w * fContact;   % 3x1
                
                if isempty(nodeMap.ids)
                    nodeMap.ids = nid;
                    nodeMap.f   = fNode;
                else
                    idx = find(nodeMap.ids == nid, 1);
                    if isempty(idx)
                        nodeMap.ids(end+1) = nid;
                        nodeMap.f(:,end+1) = fNode;
                    else
                        nodeMap.f(:,idx) = nodeMap.f(:,idx) + fNode;
                    end
                end
            end
            
            objMap(objectId) = nodeMap;
        end
    end
end
