classdef ContactDetector < handle
    % CONTACT.CONTACTDETECTOR
    %
    % 统一的接触检测门面类（当前版本：rod–rod capsule）。
    %
    % 兼容两种使用方式：
    %
    %   1) 简单几何检测（旧接口保持不变）：
    %        contacts = det.detect(scene);
    %
    %   2) 隐式动力学 / 接触刚度用的两阶段接口：
    %        det.buildPairs(scene);        % 时间步开始调用一次
    %        ...
    %        det.updateContacts(scene);    % 每次 Newton 迭代前调用
    %        contacts = det.currentContacts;
    %
    
    properties
        geomProxy              % contact.SceneGeometryProxy
        broadPhaseStrategy     % contact.BroadPhaseStrategy (e.g. BroadPhaseAllPairs)
        gapTolerance (1,1) double = -1e-6

        % === 时间步级 / 迭代级状态 ===
        pairs                  % struct 数组：broad-phase 产生的 primitive 对集合
        currentContacts        % contact.ContactPoint 数组：当前迭代的接触点
    end
    
    methods
        function obj = ContactDetector()
            obj.geomProxy          = contact.SceneGeometryProxy();
            obj.broadPhaseStrategy = contact.BroadPhaseAllPairs();
            
            % 初始化状态
            obj.pairs           = struct('idA',{},'idB',{},'objectA',{},'objectB',{});
            obj.currentContacts = contact.ContactPoint.empty(0,1);
        end
        
        %--------------------------------------------------------------
        %  旧接口：保持不变，内部复用 buildPairs + updateContacts
        %--------------------------------------------------------------
        function contacts = detect(obj, scene)
            % DETECT
            % 兼容旧用法：一次性完成 broad-phase + narrow-phase，
            % 返回当前构型下的接触点列表。
            obj.buildPairs(scene);
            obj.updateContacts(scene);
            contacts = obj.currentContacts;
        end
        
        %--------------------------------------------------------------
        %  时间步级：构建并缓存候选 primitive 对集合
        %--------------------------------------------------------------
        function buildPairs(obj, scene, varargin)
            % BUILDPairs —— 时间步级候选对构建
            %
            % 用法：
            %   det.buildPairs(scene);
            %   det.buildPairs(scene, dofState);  % dofState 目前可以忽略
            %
            % 作用：
            %   - 基于当前 scene 中各个 mesh.dofState 的节点位姿，
            %     更新 geomProxy.primitives；
            %   - 用 broad-phase 构造 primitive 候选对集合 obj.pairs。
            
            if ~isa(scene, 'scene.Scene')
                error('ContactDetector.buildPairs: 第一个参数必须是 scene.Scene。');
            end
            
            % 1) 更新几何代理
            obj.geomProxy.updateFromScene(scene);
            
            % 2) broad-phase: 生成候选 primitive 对
            obj.pairs = obj.broadPhaseStrategy.findPairs(obj.geomProxy);
            
            % 3) 清空当前接触点（留待 updateContacts 填充）
            obj.currentContacts = contact.ContactPoint.empty(0,1);
        end
        
        %--------------------------------------------------------------
        %  迭代级：在固定 pairs 集合上做 narrow-phase，更新 currentContacts
        %--------------------------------------------------------------
        function updateContacts(obj, scene, varargin)
            % UPDATECONTACTS —— Newton 迭代级几何接触更新
            %
            % 用法：
            %   det.updateContacts(scene);
            %
            % 作用：
            %   - 假定 obj.pairs 已由 buildPairs 构建完毕；
            %   - 用当前 scene / dofState 的构型更新 geomProxy.primitives；
            %   - 在固定的 pairs 集合上执行 narrow-phase；
            %   - 筛选 gap <= gapTolerance 的 pair 生成 ContactPoint，
            %     存入 obj.currentContacts。
            
            if ~isa(scene, 'scene.Scene')
                error('ContactDetector.updateContacts: 第一个参数必须是 scene.Scene。');
            end
            
            % 若尚未 buildPairs，则没有候选对
            if isempty(obj.pairs)
                obj.currentContacts = contact.ContactPoint.empty(0,1);
                return;
            end
            
            % 1) 更新几何代理到当前迭代构型
            obj.geomProxy.updateFromScene(scene);
            prims = obj.geomProxy.primitives;
            
            % 2) 在固定 pairs 集合上做 narrow-phase
            pairs_  = obj.pairs;
            cpList  = contact.ContactPoint.empty(0,1);
            
            for k = 1:numel(pairs_)
                pk    = pairs_(k);
                primA = prims(pk.idA);
                primB = prims(pk.idB);
                
                res = contact.NarrowPhase.evaluatePair(primA, primB);
                if ~res.valid
                    continue;
                end
                if res.gap > obj.gapTolerance
                    continue;
                end
                
                % 构造 ContactPoint（目前只 rod–rod）
                cp          = contact.ContactPoint();
                cp.objectA  = pk.objectA;
                cp.objectB  = pk.objectB;
                cp.primA    = pk.idA;
                cp.primB    = pk.idB;
                cp.type     = 'rod-rod';
                
                % === 新增：几何类型（line-line / line-face 等） ===
                if isfield(res, 'geomType') && ~isempty(res.geomType)
                    cp.geomType = res.geomType;
                else
                    % 兼容旧 NarrowPhase：默认当成 line-line
                    cp.geomType = 'line-line';
                end
                
                cp.pointA   = res.pointA;
                cp.pointB   = res.pointB;
                cp.normal   = res.normal;          % A -> B
                cp.gap      = res.gap;
                cp.depth    = max(0, -res.gap);
                
                if isfield(res, 'featureA')
                    cp.featureA = res.featureA;
                else
                    cp.featureA = struct();
                end
                if isfield(res, 'featureB')
                    cp.featureB = res.featureB;
                else
                    cp.featureB = struct();
                end
                
                cpList(end+1,1) = cp; %#ok<AGROW>
            end
            
            % 3) 覆盖当前接触集
            obj.currentContacts = cpList;
        end
        
        %--------------------------------------------------------------
        %  小工具：方便静态/测试场景
        %--------------------------------------------------------------
        function contacts = detectOnce(obj, scene, varargin)
            % DETECTONCE == detect(scene)，留作语义更清晰的别名
            contacts = obj.detect(scene);
        end
    end
end
