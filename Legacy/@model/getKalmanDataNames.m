function [measurementNames, exogenousNames, logNames] = getKalmanDataNames(this)

    % Transition variables marked as observed (x@) take the place of the
    % measurement variables in the Kalman filter
    inxObserved = this.Quantity.IxObserved;
    if any(inxObserved)
        inxMeasured = inxObserved;
    else
        inxMeasured = getIndexByType(this.Quantity, 1);
    end
    measurementNames = textual.stringify(this.Quantity.Name(inxMeasured));
    exogenousNames = textual.stringify(getNamesByType(this.Quantity, 5));

    inxYG = inxMeasured | getIndexByType(this.Quantity, 5);
    inxLog = this.Quantity.InxLog;
    logNames = textual.stringify(this.Quantity.Name(inxYG & inxLog));

end%
