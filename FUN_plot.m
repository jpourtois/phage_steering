function ax = FUN_plot(ax)

    % Format ticks
    ax.LineWidth = 1.5;
    ax.FontSize = 12;

    % Format axis labels
    ax.XLabel.FontSize = 12;
    ax.YLabel.FontSize = 12;

    % Format legend
    lgd = legend(ax); 
    lgd.FontSize = 11;
    lgd.Box = 'off';
    
end