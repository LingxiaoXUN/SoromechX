classdef Visualizer < handle
    % VIZ.VISUALIZER
    % 通用可视化器：支持多物体、全局节点编号、Cosserat 曲线等。
    %
    % 本版本使用 ConfigurationField + DOFState 进行几何评估：
    %   - 对 rod：使用 field.RodConfigurationField 在单元内采样中心线点
    %   - 不再调用 elem.getVisualizationNodes(...)
    %
    % 支持：
    %   - mesh.SurfaceMesh：静态三角面（世界系 vertices0）
    %   - mesh.RigidBodyMesh：刚体（仅画 node；几何建议走 attached geometry）
    %   - attached geometries：SceneObject.attachedGeometries（或兼容旧 attachedMeshes）
    %
    % 约定：
    %   - attached geometry 目前 Phase-1 默认是 geom.AttachedTriMesh，
    %     必须提供 getWorldMesh(dofStateLocal) -> (Vw, F)

    properties
        fig
        ax

        autoAxis   = true;          % 默认自动缩放
        axisLimits = [];            % [xmin xmax; ymin ymax; zmin zmax]

        nodeHandles
        nodeTextHandles
        elemHandles

        % 配置
        nSamplesRod = 10;       % Cosserat rod 的曲线采样数
        showNodeID  = true;
        showElemID  = false;
        showNode    = true;

        % --- surface / patch 可视化相关（surface + attached geometry 复用） ---
        showSurface       logical = true;   % 是否绘制面物体
        surfaceAlpha      double  = 0.3;    % 面片透明度
        showSurfaceEdges  logical = true;   % 是否显示面片边界

        % --- rigid body 可视化相关 ---
        showRigidBodyNode logical = true;   % 是否绘制刚体 node（SE3 原点）
        showRigidBodyMesh logical = false;  % 是否直接绘制 RigidBodyMesh 自带三角面（建议用 attached geometry 替代）

        % --- attached geometry ---
        showAttachedGeometry logical = true;  % 是否绘制 SceneObject 的 attachedGeometries / attachedMeshes

        colors

        % 每个物体在全局节点序号中的偏移：globalNode = nodeOffset(objIndex) + localID
        nodeOffset
    end

    methods
        function obj = Visualizer()
            obj.fig = figure('Color','white');
            set(obj.fig, 'WindowState', 'maximized');
            obj.ax  = axes(obj.fig);
            hold(obj.ax, 'on');
            axis(obj.ax, 'equal');
            grid(obj.ax, 'on');
            xlabel(obj.ax, 'x'); ylabel(obj.ax, 'y'); zlabel(obj.ax, 'z');
            view(3);

            obj.nodeHandles     = gobjects(0);
            obj.nodeTextHandles = gobjects(0);
            obj.elemHandles     = gobjects(0);

            obj.colors = lines(20);
        end

        function update(obj, scene, maps)
            if nargin < 3 || ~isfield(maps, 'nodeOffset')
                error('Visualizer.update: 需要 maps.nodeOffset（来自 assembleGlobal）。');
            end
            obj.nodeOffset = maps.nodeOffset;

            % 清理上一帧
            obj.deleteOld();

            Nobj    = numel(scene.objects);
            colorID = 1;

            for oi = 1:Nobj
                so    = scene.objects{oi};
                color = obj.colors(mod(colorID-1, size(obj.colors,1)) + 1, :);
                colorID = colorID + 1;

                obj.drawObject(so, color, oi);
            end

            % ===== 轴控制 =====
            if obj.autoAxis
                axis(obj.ax, 'tight');
                axis(obj.ax, 'equal');
            else
                if ~isempty(obj.axisLimits)
                    xlim(obj.ax, obj.axisLimits(1,:));
                    ylim(obj.ax, obj.axisLimits(2,:));
                    zlim(obj.ax, obj.axisLimits(3,:));
                end
                set(obj.ax, 'XLimMode','manual', ...
                            'YLimMode','manual', ...
                            'ZLimMode','manual');
                daspect(obj.ax, [1 1 1]);
            end

            drawnow limitrate;
        end

        %% -------------------------------------------------------
        function drawObject(obj, so, color, objectIndex)
            % 绘制单个 SceneObject：
            %  - mesh.SurfaceMesh   -> drawSurfaceObject
            %  - mesh.RigidBodyMesh -> drawRigidBodyObject (node + optional fallback mesh)
            %  - 默认 rod            -> drawRodObject
            %  - 最后统一 drawAttachedGeometries

            if ~isprop(so, 'mesh') || isempty(so.mesh)
                return;
            end

            msh = so.mesh;

            % === static surface object ===
            if isa(msh, 'mesh.SurfaceMesh')
                obj.drawSurfaceObject(so, color, objectIndex);
                obj.drawAttachedGeometries(so, color); % 一般不会有，但保持通用
                return;
            end

            % === rigid body object ===
            if isa(msh, 'mesh.RigidBodyMesh')
                obj.drawRigidBodyObject(so, color, objectIndex);
                obj.drawAttachedGeometries(so, color); % 刚体表面优先走 attached geometry
                return;
            end

            % === 默认：Cosserat rod ===
            obj.drawRodObject(so, color, objectIndex);
            obj.drawAttachedGeometries(so, color);
        end

        %% ---------------- Rod ----------------
        function drawRodObject(obj, so, color, objectIndex)
            topo        = so.mesh.topo;
            dofStateLoc = so.mesh.dofState;
            elems       = so.mesh.elements;

            Nn = topo.Nn;
            Ne = topo.Ne;

            % ==== 节点绘制 ====
            obj.nodeHandles(end+1:end+Nn)     = gobjects(Nn,1);
            obj.nodeTextHandles(end+1:end+Nn) = gobjects(Nn,1);

            if obj.showNode
                for i = 1:Nn
                    Ti  = dofStateLoc.getNodePoseSE3(i);
                    pos = Ti(1:3,4);

                    h = plot3(obj.ax, pos(1), pos(2), pos(3), ...
                        'o', 'MarkerFaceColor', color, ...
                        'MarkerEdgeColor', 'k', 'MarkerSize', 6);

                    obj.nodeHandles(end-Nn+i) = h;

                    if obj.showNodeID
                        globalID = obj.nodeOffset(objectIndex) + i;
                        ht = text(obj.ax, pos(1), pos(2), pos(3), ...
                            sprintf('%d', globalID), ...
                            'Color', 'red', 'FontSize', 10);
                        obj.nodeTextHandles(end-Nn+i) = ht;
                    end
                end
            end

            % ==== 单元绘制（RodConfigurationField）====
            obj.elemHandles(end+1:end+Ne) = gobjects(Ne,1);
            cfgField = field.RodConfigurationField(1:Ne);

            for e = 1:Ne
                elem = elems{e};
                P = cfgField.evalElementCenterline(elem, topo, dofStateLoc, obj.nSamplesRod);

                hh = plot3(obj.ax, P(1,:), P(2,:), P(3,:), ...
                    '-', 'Color', color, 'LineWidth', 2);

                obj.elemHandles(end-Ne+e) = hh;

                if obj.showElemID
                    mid = mean(P,2);
                    text(obj.ax, mid(1), mid(2), mid(3), sprintf('%d', e), ...
                        'Color','blue', 'FontSize',10);
                end
            end
        end

        %% ---------------- Static SurfaceMesh ----------------
        function drawSurfaceObject(obj, so, color, objectIndex) %#ok<INUSD>
            if ~obj.showSurface
                return;
            end

            msh = so.mesh;
            if ~isa(msh, 'mesh.SurfaceMesh')
                return;
            end

            if ~isprop(msh, 'vertices0') || ~isprop(msh, 'faces')
                return;
            end

            V = msh.vertices0;   % 世界系（静态）
            F = msh.faces;

            if isempty(V) || isempty(F)
                return;
            end

            edgeColor = obj.getEdgeColor_();

            h = patch(obj.ax, ...
                'Vertices', V, ...
                'Faces',    F, ...
                'FaceColor', color, ...
                'FaceAlpha', obj.surfaceAlpha, ...
                'EdgeColor', edgeColor, ...
                'LineWidth', 0.5);

            obj.elemHandles(end+1,1) = h;
        end

        %% ---------------- RigidBodyMesh ----------------
        function drawRigidBodyObject(obj, so, color, objectIndex)
            msh = so.mesh;
            if ~isa(msh, 'mesh.RigidBodyMesh')
                return;
            end

            % 1) 可选：绘制刚体唯一 node（SE3 原点）
            if obj.showRigidBodyNode && obj.showNode
                T   = msh.getPose();
                pos = T(1:3,4);

                obj.nodeHandles(end+1,1) = plot3(obj.ax, pos(1), pos(2), pos(3), ...
                    's', 'MarkerFaceColor', color, ...
                    'MarkerEdgeColor', 'k', 'MarkerSize', 7);

                if obj.showNodeID
                    globalID = obj.nodeOffset(objectIndex) + 1; % rigid 只有一个节点 local=1
                    obj.nodeTextHandles(end+1,1) = text(obj.ax, pos(1), pos(2), pos(3), ...
                        sprintf('%d', globalID), 'Color','red', 'FontSize', 10);
                end
            end

            % 2) RigidBodyMesh 自带三角面（fallback / debug）
            %    推荐：刚体表面走 attached geometry（更通用）
            if ~obj.showRigidBodyMesh
                return;
            end

            if ~isprop(msh, 'verticesBody') || ~isprop(msh, 'faces')
                return;
            end

            % 尽量调用统一接口
            if ismethod(msh, 'getWorldMesh')
                [Vw, F] = msh.getWorldMesh();
            else
                T = msh.getPose();
                R = T(1:3,1:3);
                p = T(1:3,4);
                Vw = (R * msh.verticesBody.' + p).';
                F  = msh.faces;
            end

            if isempty(Vw) || isempty(F)
                return;
            end

            edgeColor = obj.getEdgeColor_();

            h = patch(obj.ax, ...
                'Vertices', Vw, ...
                'Faces',    F, ...
                'FaceColor', color, ...
                'FaceAlpha', obj.surfaceAlpha, ...
                'EdgeColor', edgeColor, ...
                'LineWidth', 0.5);

            obj.elemHandles(end+1,1) = h;
        end

        %% ---------------- Attached Geometries ----------------
        function drawAttachedGeometries(obj, so, color)
            if ~obj.showAttachedGeometry
                return;
            end

            if ~isprop(so,'mesh') || isempty(so.mesh) || ~isprop(so.mesh,'dofState') || isempty(so.mesh.dofState)
                return;
            end
            dofStateLoc = so.mesh.dofState;

            geoms = obj.getAttachedGeometries_(so);
            if isempty(geoms)
                return;
            end

            edgeColor = obj.getEdgeColor_();

            for k = 1:numel(geoms)
                g = geoms{k};
                if isempty(g)
                    continue;
                end

                % Phase-1: 期望 attached geometry 有 getWorldMesh(dofStateLocal)
                if ismethod(g, 'getWorldMesh')
                    [Vw, F] = g.getWorldMesh(dofStateLoc);
                elseif ismethod(g, 'getWorldVertices') && isprop(g,'faces')
                    Vw = g.getWorldVertices(dofStateLoc);
                    F  = g.faces;
                else
                    warning('Visualizer: attached geometry #%d has no getWorldMesh/getWorldVertices interface. Skip.', k);
                    continue;
                end

                if isempty(Vw) || isempty(F)
                    continue;
                end

                h = patch(obj.ax, ...
                    'Vertices', Vw, ...
                    'Faces',    F, ...
                    'FaceColor', color, ...
                    'FaceAlpha', obj.surfaceAlpha, ...
                    'EdgeColor', edgeColor, ...
                    'LineWidth', 0.5);

                obj.elemHandles(end+1,1) = h;
            end
        end

        %% -------------------------------------------------------
        function deleteOld(obj)
            deleteValid(obj.nodeHandles);
            deleteValid(obj.nodeTextHandles);
            deleteValid(obj.elemHandles);

            obj.nodeHandles     = gobjects(0);
            obj.nodeTextHandles = gobjects(0);
            obj.elemHandles     = gobjects(0);
        end
    end

    methods (Access = private)
        function geoms = getAttachedGeometries_(obj, so) %#ok<MANU>
            % 优先新命名 attachedGeometries，其次兼容旧 attachedMeshes
            geoms = {};

            if isprop(so, 'attachedGeometries') && ~isempty(so.attachedGeometries)
                geoms = so.attachedGeometries;
                return;
            end

            if isprop(so, 'attachedMeshes') && ~isempty(so.attachedMeshes)
                geoms = so.attachedMeshes;
                return;
            end

            % 若 SceneObject 提供 getter，则可进一步用 getter（可选）
            if ismethod(so, 'getAttachedGeometries')
                try
                    geoms = so.getAttachedGeometries();
                catch
                end
            end
        end

        function edgeColor = getEdgeColor_(obj)
            if obj.showSurfaceEdges
                edgeColor = [0 0 0];
            else
                edgeColor = 'none';
            end
        end
    end
end

function deleteValid(h)
    if isempty(h), return; end
    for i = 1:numel(h)
        if isgraphics(h(i)), delete(h(i)); end
    end
end
