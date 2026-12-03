function drawEdges(cells,E,color,width)
% Draw all segments in one graphics object, separated by NaNs.
if isempty(E), return; end
s=E.SourceNode; t=E.TargetNode; gap=nan(1,height(E));
x=[cells.X(s)';cells.X(t)';gap]; y=[cells.Y(s)';cells.Y(t)';gap];
plot(x(:),y(:),'-','Color',color,'LineWidth',width);
end
