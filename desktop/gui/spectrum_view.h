#pragma once

#include <QtWidgets>
#include <QMouseEvent>
#include <QWheelEvent>
#include <QPainterPath>
#include <QSvgGenerator>
#include <QSaveFile>
#include <QImageWriter>
#include <cmath>
#include <algorithm>
#include <utility>
#include <functional>

class SpectrumView : public QLabel
{
    QVector<QPointF> points;
    QColor curveColor{30,90,190};
    QString curveLabel = "NMR spectrum";

    struct Component {
        QVector<QPointF> data;
        QString label;
        QColor color;
        bool visible = true;
        double low = 0;
        double high = 0;
    };
    QVector<Component> components; // groups followed by signed interference
    bool totalVisible = true;
    double totalPeak = 0;
    double fullBottom = 0;

    double xmin = 0;
    double xmax = 1;
    double ymin = 0;
    double ymax = 1;
    bool yZoomed = false;
    double fullTop = 1;

    enum DragMode { None, Zoom, Pan };
    DragMode drag = None;

    QPointF dragStart, dragEnd, cursorPos;
    double panMin = 0, panMax = 1;
    double panYmin = 0, panYmax = 1;
    bool panYWasZoomed = false;
    bool windowPanEnabled = false;
    bool overview = false;
    std::function<void(double,double)> windowPanHandler;
    bool cursorVisible = false;

    QToolButton *resetButton;

    QRectF plotRect() const
    {
        return QRectF(82, 40,
                      width()-140, height()-105);
    }

    double frequencyAt(double px) const
    {
        QRectF r = plotRect();
        double t = (px-r.left())/r.width();
        return xmin+t*(xmax-xmin);
    }

    double axisIntensityAt(double py) const
    {
        QRectF r = plotRect();

        return ymin + (ymax-ymin) *
            (r.bottom()-py)/r.height();
    }

    void setYRange(double lo, double hi)
    {
        double range = fullTop - fullBottom;
        double span = std::clamp(
            hi-lo, range*1e-8, range*100);

        // The viewport may extend below zero even when the spectrum
        // itself is nonnegative. Keep vertical zoom anchored to the cursor.
        const double top = lo+span;
        if (!std::isfinite(lo) || !std::isfinite(top) || top <= lo)
            return;
        ymin = lo;
        ymax = top;
        yZoomed = true;

        update();
    }

    static double sampleAt(const QVector<QPointF> &data, double x)
    {
        auto it = std::lower_bound(
            data.cbegin(), data.cend(), x,
            [](const QPointF &v, double f)
            {
                return v.x() < f;
            });

        if (it == data.cbegin())
            return data.first().y();

        if (it == data.cend())
            return data.last().y();

        const auto &a = *(it-1);
        const auto &b = *it;

        double t = (x-a.x())/(b.x()-a.x());

        return a.y()+t*(b.y()-a.y());
    }

    void updateFullY()
    {
        double lo = 0, hi = totalVisible ? totalPeak : 0;
        for (const auto &c : components)
            if (c.visible) {
                lo = std::min(lo, c.low);
                hi = std::max(hi, c.high);
            }

        fullBottom = lo*1.08;
        fullTop = hi*1.08;
        if (!(fullTop > fullBottom))
            fullTop = 1.0;
    }

    static bool readCurve(const QString &path, double scale,
                          QVector<QPointF> &data,
                          double &peak,
                          const QVector<QPointF> *reference = nullptr,
                          const std::function<bool()> &shouldCancel = {})
    {
        QFile file(path);
        if (!file.open(QIODevice::ReadOnly | QIODevice::Text) ||
            file.readLine().trimmed() != "frequency_hz,intensity")
            return false;
        peak = 0;
        while (!file.atEnd()) {
            if (shouldCancel && (data.size()%4096)==0 && shouldCancel())
                return false;
            const auto parts = file.readLine().trimmed().split(',');
            if (parts.size() != 2)
                return false;
            bool okX, okY;
            double x = parts[0].toDouble(&okX);
            double y = parts[1].toDouble(&okY)*scale;
            if (!okX || !okY || !std::isfinite(x) || !std::isfinite(y) ||
                x < 0 || y < 0 ||
                (!data.isEmpty() && x <= data.last().x()) ||
                (reference && (data.size() >= reference->size() ||
                               x != reference->at(data.size()).x())))
                return false;
            data.append(QPointF(x,y));
            peak = std::max(peak,y);
        }
        return file.error() == QFileDevice::NoError && data.size() >= 2 &&
               (!reference || data.size() == reference->size());
    }

    void setXRange(double lo, double hi)
    {
        double a = points.first().x();
        double b = points.last().x();
        double span = b-a;

        double minSpan = std::min(
            span, 2*(points[1].x()-a));

        double w = std::clamp(
            hi-lo, minSpan, span);

        if (w >= span)
        {
            xmin = a;
            xmax = b;
        }
        else
        {
            xmin = std::clamp(
                lo, a, std::max(a,b-w));

            xmax = xmin+w;
        }

        update();
    }

    // In a local window allow live panning beyond the cached samples.
    // Outside samples are not extrapolated; request a new window on release.
    void panTo(const QPointF &position)
    {
        const QRectF r = plotRect();
        const double span = panMax-panMin;
        const double ySpan = panYmax-panYmin;
        if (!(r.width() > 0 && r.height() > 0 &&
              span > 0 && ySpan > 0))
            return;

        // Use the original ranges throughout the drag to avoid cumulative
        // rounding and preserve the exact magnification of both axes.
        // A small dead zone prevents accidental cross-axis motion.
        const double dx = position.x()-dragStart.x();
        const double dy = position.y()-dragStart.y();
        const double xOffset = std::abs(dx) > 2 ? -dx*span/r.width() : 0;
        const double yOffset = std::abs(dy) > 2 ? dy*ySpan/r.height() : 0;
        double lo = panMin+xOffset;

        if (windowPanEnabled && windowPanHandler) {
            lo = std::max(0.0,lo);
            double hi = lo+span;
            if (std::isfinite(lo) && std::isfinite(hi) && hi > lo) {
                xmin = lo;
                xmax = hi;
            }
        } else {
            setXRange(lo,lo+span);
        }

        // Positive screen displacement moves the curves downward.
        // Negative Y limits are display coordinates, not negative
        // spectral strengths. No spectrum processing is required.
        const double bottom = panYmin+yOffset;
        const double top = panYmax+yOffset;
        if (std::isfinite(bottom) && std::isfinite(top) && top > bottom) {
            ymin = bottom;
            ymax = top;
            yZoomed = panYWasZoomed || bottom != panYmin || top != panYmax;
        }
        update();
    }

    bool beyondSamples() const
    {
        return !points.isEmpty() &&
               (xmin < points.first().x() || xmax > points.last().x());
    }

public:
    explicit SpectrumView(
        const QString &text,
        QWidget *parent = nullptr)
        : QLabel(text, parent)
    {
        setMouseTracking(true);
        setFocusPolicy(Qt::StrongFocus);

        resetButton = new QToolButton(this);
        resetButton->setText("Reset zoom");
        resetButton->hide();

        connect(resetButton, &QToolButton::clicked,
                this, [this]() { resetZoom(); });
    }

    void setPresentation(
        const QColor &color, const QString &label)
    {
        curveColor = color;
        curveLabel = label;
        update();
    }

    void setWindowPanHandler(std::function<void(double,double)> handler)
    {
        windowPanHandler = std::move(handler);
    }

    void setOverview(bool enabled)
    {
        overview = enabled;
        update();
    }

    void setWindowPanEnabled(bool enabled)
    {
        windowPanEnabled = enabled;
        setToolTip(enabled ?
            "Wheel: horizontal zoom. Shift+wheel: vertical zoom. "
            "Right-drag: pan both axes. Newly exposed frequencies are rendered from cached transitions." :
            "Wheel: horizontal zoom. Shift+wheel: vertical zoom. Right-drag: pan both axes.");
    }

    void resetZoom()
    {
        if (points.isEmpty())
            return;

        xmin = points.first().x();
        xmax = points.last().x();
        ymin = fullBottom;
        ymax = fullTop;
        yZoomed = false;
        cursorVisible = false;

        drag = None;
        unsetCursor();
        update();
    }

    void setText(const QString &text)
    {
        points.clear();
        components.clear();
        overview = false;
        setWindowPanEnabled(false);
        totalVisible = true;
        totalPeak = 0;
        drag = None;
        cursorVisible = false;

        resetButton->hide();
        unsetCursor();

        QLabel::setText(text);
        update();
    }

    bool hasSpectrum() const
    {
        return !points.isEmpty();
    }

    // Index 0 is the total, then the groups, then interference.
    bool isComponentVisible(int index) const
    {
        if (index == 0)
            return totalVisible;
        return index > 0 && index <= components.size() &&
               components[index-1].visible;
    }

    void setComponentVisible(int index, bool visible)
    {
        if (index == 0)
            totalVisible = visible;
        else if (index > 0 && index <= components.size())
            components[index-1].visible = visible;
        else
            return;
        updateFullY();
        if (!yZoomed) {
            ymin = fullBottom;
            ymax = fullTop;
        }
        update();
    }

    bool loadCsv(const QString &path,
                 bool preserveZoom = false,
                 double intensityScale = 1.0,
                 bool preserveY = false,
                 const std::function<bool()> &shouldCancel = {})
    {
        return loadGroupCsv(path, {}, {}, {}, preserveZoom, intensityScale,
                            preserveY,shouldCancel);
    }

    // Read atomically: if any component/grid fails, retain the old plot.
    // Every curve gets the same display normalization, including the
    // signed difference. No per-component scaling or interpolation.
    bool loadGroupCsv(const QString &path,
                      const QStringList &groupPaths,
                      const QStringList &labels,
                      const QList<QColor> &colors,
                      bool preserveZoom = false,
                      double intensityScale = 1.0,
                      bool preserveY = false,
                      const std::function<bool()> &shouldCancel = {})
    {
        if (!std::isfinite(intensityScale) || intensityScale <= 0 ||
            groupPaths.size() != labels.size() ||
            groupPaths.size() != colors.size())
            return false;

        bool keep = preserveZoom && hasSpectrum();
        bool keepX = keep && (xmin > points.first().x() ||
                              xmax < points.last().x());
        bool keepY = (keep || (preserveY && hasSpectrum())) && yZoomed;
        double oldXmin = xmin, oldXmax = xmax;
        double oldYmin = ymin, oldYmax = ymax;

        QVector<QPointF> data;
        double peak = 0;
        if (!readCurve(path,intensityScale,data,peak,nullptr,shouldCancel))
            return false;

        QVector<Component> next;
        for (qsizetype g = 0; g < groupPaths.size(); ++g) {
            Component c;
            c.label = labels[g];
            c.color = colors[g];
            if (!readCurve(groupPaths[g], intensityScale, c.data,
                           c.high, &data,shouldCancel))
                return false;
            next.append(std::move(c));
        }

        if (!next.isEmpty()) {
            Component cross;
            cross.label = "Interference";
            cross.color = QColor(145,45,165);
            cross.data.reserve(data.size());
            for (qsizetype i = 0; i < data.size(); ++i) {
                if (shouldCancel && (i%4096)==0 && shouldCancel())
                    return false;
                long double value = data[i].y();
                for (const auto &c : next)
                    value -= c.data[i].y();
                double y = static_cast<double>(value);
                if (!std::isfinite(y))
                    return false;
                cross.data.append(QPointF(data[i].x(), y));
                cross.low = std::min(cross.low,y);
                cross.high = std::max(cross.high,y);
            }
            next.append(std::move(cross));
        }

        // Do not replace any curve until every channel is read and
        // cancellation has been checked.
        if (shouldCancel && shouldCancel())
            return false;

        bool sameChannels = !next.isEmpty() &&
                            next.size() == components.size();
        if (sameChannels)
            for (qsizetype i = 0; i < next.size(); ++i)
                if (next[i].label != components[i].label)
                    sameChannels = false;

        if (sameChannels) {
            for (qsizetype i = 0; i < next.size(); ++i)
                next[i].visible = components[i].visible;
        } else {
            totalVisible = true;
        }

        points.swap(data);
        components.swap(next);
        totalPeak = peak;
        updateFullY();

        QLabel::setText(QString());
        resetButton->show();
        resetZoom();

        if (keepX && oldXmax > points.first().x() &&
                     oldXmin < points.last().x())
            setXRange(oldXmin, oldXmax);
        if (keepY) {
            ymin = oldYmin;
            ymax = oldYmax;
            yZoomed = true;
        }

        update();
        return true;
    }

    // Export the current axes and visible components, not a screenshot
    // of the widget. SVG contains painter paths and text; PNG uses a
    // three-times supersampled canvas with 300 dpi metadata.
    QString savePlot(const QString &path, bool svg)
    {
        if (!hasSpectrum() || drag != None || beyondSamples())
            return "No complete spectrum view to export.";
        const QSize canvas(1200,750);
        QSaveFile file(path);
        if (!file.open(QIODevice::WriteOnly))
            return file.errorString();

        if (svg) {
            QSvgGenerator generator;
            generator.setOutputDevice(&file);
            generator.setSize(canvas);
            generator.setViewBox(QRect(QPoint(0,0),canvas));
            generator.setResolution(96);
            generator.setTitle(curveLabel);
            generator.setDescription(
                "SpinSpec Desktop; current frequency and intensity axes; visible AC components.");
            QPainter p;
            if (!p.begin(&generator))
                return "Cannot initialize SVG export.";
            paintPlot(p,canvas,false,3);
            if (!p.end())
                return "Cannot finish SVG export.";
        } else {
            constexpr int factor = 3;
            QImage image(canvas.width()*factor,canvas.height()*factor,
                         QImage::Format_ARGB32_Premultiplied);
            if (image.isNull())
                return "Cannot allocate the PNG image.";
            image.fill(Qt::white);
            QPainter p;
            if (!p.begin(&image))
                return "Cannot initialize PNG export.";
            p.scale(factor,factor);
            paintPlot(p,canvas,false,factor);
            if (!p.end())
                return "Cannot finish PNG rendering.";
            image.setDotsPerMeterX(11811);
            image.setDotsPerMeterY(11811);
            QImageWriter writer(&file,"png");
            if (!writer.write(image))
                return writer.errorString();
        }

        if (file.error() != QFileDevice::NoError)
            return file.errorString();
        if (file.pos() <= 0)
            return "Image export produced no data.";
        if (!file.commit())
            return file.errorString();
        return {};
    }

protected:
    void resizeEvent(QResizeEvent *event) override
    {
        QLabel::resizeEvent(event);

        resetButton->setGeometry(
            width()-110, 5, 100, 25);
    }

    void wheelEvent(QWheelEvent *event) override
    {
        if (points.isEmpty() ||
            !plotRect().contains(event->position()) ||
            drag != None)
        {
            event->ignore();
            return;
        }

        const bool vertical = event->modifiers().testFlag(Qt::ShiftModifier);
        const QPoint angle = event->angleDelta();
        const QPoint pixel = event->pixelDelta();

        // Some Windows mouse drivers translate Shift+wheel into a
        // horizontal wheel event. Accept that representation as well.
        double steps = angle.y()/120.0;
        if (steps == 0 && vertical)
            steps = angle.x()/120.0;
        if (steps == 0)
            steps = pixel.y()/60.0;
        if (steps == 0 && vertical)
            steps = pixel.x()/60.0;
        if (steps == 0) {
            event->ignore();
            return;
        }

        steps = std::clamp(steps,-20.0,20.0);
        const double factor = std::pow(1.25,-steps);

        if (vertical)
        {
            // When zero is visible, keep the baseline fixed in screen
            // coordinates. Both signs of the wheel change the axis span
            // symmetrically, including for signed interference curves.
            const double anchor = ymin<=0.0 && ymax>=0.0 ? 0.0 :
                axisIntensityAt(event->position().y());
            const double t = (anchor-ymin)/(ymax-ymin);
            const double range = fullTop-fullBottom;
            const double span = std::clamp((ymax-ymin)*factor,
                                            range*1e-8,range*100.0);
            setYRange(anchor-t*span,anchor+(1.0-t)*span);
        }
        else
        {
            const double x = frequencyAt(event->position().x());
            const double t = (x-xmin)/(xmax-xmin);
            const double a = points.first().x();
            const double b = points.last().x();
            const double span = b-a;
            const double minSpan = std::min(span,2*(points[1].x()-a));
            const double requested = (xmax-xmin)*factor;

            // Refine the binned overview on zoom in. For zoom out
            // beyond the cached samples, request a larger window from
            // the existing SSP instead of clamping to the old plot.
            if (overview && windowPanHandler && steps>0) {
                const double lo=std::max(a,x-t*requested);
                const double hi=std::min(b,x+(1.0-t)*requested);
                if (hi>lo)
                    windowPanHandler(lo,hi);
            } else if (windowPanEnabled && windowPanHandler &&
                       steps<0 && requested>0.0) {
                const double w=std::max(minSpan,requested);
                const double lo=std::max(0.0,x-t*w);
                const double hi=lo+w;
                if (std::isfinite(lo) && std::isfinite(hi) && hi>lo) {
                    if (lo<a || hi>b)
                        windowPanHandler(lo,hi);
                    else
                        setXRange(lo,hi);
                }
            } else {
                const double w=std::clamp(requested,minSpan,span);
                setXRange(x-t*w,x+(1.0-t)*w);
            }
        }

        cursorPos = event->position();
        cursorVisible = true;

        update();
        event->accept();
    }

    void mousePressEvent(QMouseEvent *event) override
    {
        if (points.isEmpty() ||
            !plotRect().contains(event->position()))
            return;

        dragStart = dragEnd = event->position();

        if (event->button() == Qt::LeftButton)
        {
            drag = Zoom;
            setCursor(Qt::CrossCursor);
        }
        else if (event->button() == Qt::RightButton)
        {
            drag = Pan;

            panMin = xmin;
            panMax = xmax;
            panYmin = ymin;
            panYmax = ymax;
            panYWasZoomed = yZoomed;

            setCursor(Qt::ClosedHandCursor);
        }

        update();
    }

    void mouseMoveEvent(QMouseEvent *event) override
    {
        if (points.isEmpty())
            return;

        cursorPos = event->position();

        QRectF r = plotRect();

        cursorVisible = r.contains(cursorPos);

        dragEnd = cursorPos;

        if (drag == Pan)
            panTo(dragEnd);

        update();
    }

    void mouseReleaseEvent(QMouseEvent *event) override
    {
        bool requestWindow = false;
        double requestedLo = 0, requestedHi = 0;
        if (drag == Pan && event->button() == Qt::RightButton) {
            panTo(event->position());
            if (windowPanEnabled && windowPanHandler && beyondSamples()) {
                requestWindow = std::abs(event->position().x()-dragStart.x()) > 2;
                requestedLo = xmin;
                requestedHi = xmax;
                // Keep the previous valid view while the asynchronous
                // renderer runs, or if the request cannot be accepted.
                xmin = panMin;
                xmax = panMax;
            }
        }

        if (drag == Zoom &&
            event->button() == Qt::LeftButton)
        {
            QRectF r = plotRect();

            double a = std::clamp(
                dragStart.x(),r.left(),r.right());

            double b = std::clamp(
                event->position().x(),
                r.left(),r.right());

            double c = std::clamp(
                dragStart.y(),r.top(),r.bottom());

            double d = std::clamp(
                event->position().y(),
                r.top(),r.bottom());

            if (overview && windowPanHandler && std::abs(a-b)>5) {
                requestedLo = frequencyAt(std::min(a,b));
                requestedHi = frequencyAt(std::max(a,b));
                requestWindow = requestedHi > requestedLo;
            } else if (std::abs(a-b) > 5)
                setXRange(
                    frequencyAt(std::min(a,b)),
                    frequencyAt(std::max(a,b)));

            if (std::abs(c-d) > 5)
                setYRange(
                    axisIntensityAt(std::max(c,d)),
                    axisIntensityAt(std::min(c,d)));
        }

        drag = None;
        unsetCursor();
        update();
        if (requestWindow)
            windowPanHandler(requestedLo,requestedHi);
    }

    void mouseDoubleClickEvent(
        QMouseEvent *event) override
    {
        if (event->button() == Qt::LeftButton)
            resetZoom();
    }

    void leaveEvent(QEvent *event) override
    {
        cursorVisible = false;
        update();
        QLabel::leaveEvent(event);
    }

    void paintEvent(QPaintEvent *event) override
    {
        if (points.isEmpty())
        {
            QLabel::paintEvent(event);
            return;
        }

        QPainter p(this);
        paintPlot(p,size(),true,1);
    }

    void paintPlot(QPainter &p, const QSize &canvas, bool interactive,
                   int sampleDensity)
    {
        p.fillRect(QRect(QPoint(0,0),canvas),Qt::white);
        p.setRenderHint(QPainter::Antialiasing);
        p.setRenderHint(QPainter::TextAntialiasing);

        QRectF r = plotRect();
        if (!interactive) {
            // Use logical pixel fonts so that PNG supersampling and SVG
            // resolution metadata do not alter the layout.
            QFont exportFont = font();
            exportFont.setPixelSize(16);
            p.setFont(exportFont);

            const double left = 112.0;
            const double plotWidth = canvas.width()-180.0;
            double legendX = left, legendY = 35.0;
            const QFontMetricsF metrics(p.font());
            const double rowHeight = std::max(24.0,metrics.height()+6.0);
            bool hasLegend = false;

            auto legendItem = [&](const QString &label, const QColor &color) {
                const QString name = metrics.elidedText(
                    label,Qt::ElideRight,plotWidth-50.0);
                const double textWidth = metrics.horizontalAdvance(name);
                const double itemWidth = 44.0+textWidth;
                if (legendX > left && legendX+itemWidth > left+plotWidth) {
                    legendX = left;
                    legendY += rowHeight;
                }
                p.setPen(QPen(color,2.0));
                p.drawLine(QPointF(legendX,legendY+rowHeight/2),
                           QPointF(legendX+24,legendY+rowHeight/2));
                p.setPen(Qt::black);
                p.drawText(QRectF(legendX+30,legendY,textWidth+3,rowHeight),
                           Qt::AlignLeft | Qt::AlignVCenter,name);
                legendX += itemWidth;
                hasLegend = true;
            };

            if (!components.isEmpty()) {
                if (totalVisible)
                    legendItem("Total",curveColor);
                for (const auto &c : components)
                    if (c.visible)
                        legendItem(c.label,c.color);
            }

            const double top = hasLegend ? legendY+rowHeight+12 : 44;
            r = QRectF(left,top,plotWidth,canvas.height()-top-70);
        }

        if (r.width() < 40 || r.height() < 40)
            return;

        double span = xmax-xmin;

        int decimals = std::clamp(
            int(std::ceil(-std::log10(span/5)))+1,
            0,9);

        auto map = [&](const QPointF &v)
        {
            return QPointF(
                r.left()+r.width()*(v.x()-xmin)/span,
                r.bottom()-r.height()*(v.y()-ymin)/(ymax-ymin));
        };

        int ticks = std::clamp(
            int(r.width()/120),2,5);

        // Axes and grid.
        for (int i = 0; i <= ticks; ++i)
        {
            double t = double(i)/ticks;

            double x = r.left()+r.width()*t;
            double y = r.bottom()-r.height()*t;

            p.setPen(QColor(225,225,225));

            p.drawLine(
                QPointF(x,r.top()),
                QPointF(x,r.bottom()));

            p.drawLine(
                QPointF(r.left(),y),
                QPointF(r.right(),y));

            p.setPen(Qt::black);

            p.drawText(
                QRectF(x-60,r.bottom()+5,120,20),
                Qt::AlignCenter,
                QString::number(
                    xmin+span*t,'f',decimals));

            p.drawText(
                QRectF(interactive ? 0.0 : 27.0,y-12,
                       r.left()-(interactive ? 6.0 : 33.0),24),
                Qt::AlignRight | Qt::AlignVCenter,
                QString::number(ymin+(ymax-ymin)*t,'g',6));
        }

        if (ymin < 0 && ymax > 0) {
            double y = map(QPointF(xmin,0)).y();
            p.setPen(QPen(QColor(150,150,150),1,Qt::DashLine));
            p.drawLine(QPointF(r.left(),y),QPointF(r.right(),y));
        }

        p.setPen(Qt::black);
        p.drawRect(r);

        p.drawText(
            QRectF(r.left(),r.bottom()+27,
                   r.width(),20),
            Qt::AlignCenter,"Frequency (Hz)");

        if (!interactive) {
            p.save();
            p.translate(18,r.center().y());
            p.rotate(-90);
            p.drawText(QRectF(-r.height()/2,-12,r.height(),24),
                       Qt::AlignCenter,overview ? "AC strength / bin" : "Intensity (arb. units)");
            p.restore();
        }

        QString info = curveLabel;

        if (interactive && drag == Pan && beyondSamples())
            info = QString("Release to render %1 - %2 Hz")
                .arg(xmin,0,'f',std::max(3,decimals))
                .arg(xmax,0,'f',std::max(3,decimals));
        else if (interactive && cursorVisible)
        {
            double f = frequencyAt(cursorPos.x());

            info = QString("%1 Hz").arg(f,0,'f',std::max(3,decimals));
            if (f < points.first().x() || f > points.last().x())
                info += " | Outside loaded window";
            else if (overview)
                info += " | Binned AC strength (zoom for line shape)";
            else if (totalVisible)
                info += QString(" | %1: %2")
                    .arg(components.isEmpty() ? QString("I") : QString("Total"))
                    .arg(sampleAt(points,f),0,'g',6);
            else
                for (const auto &c : components)
                    if (c.visible) {
                        info += QString(" | %1: %2")
                            .arg(c.label).arg(sampleAt(c.data,f),0,'g',6);
                        break;
                    }
        }

        p.drawText(
            QRectF(r.left(),5,
                   std::max(1.0,r.width()-(interactive ? 70 : 0)),25),
            Qt::AlignLeft | Qt::AlignVCenter,
            info);

        p.save();
        p.setClipRect(r);

        // Grey areas are not yet rendered. Do not invent constant
        // continuations of the Lorentzian tails beyond the loaded grid.
        if (xmin < points.first().x()) {
            double edge = std::clamp(map(QPointF(points.first().x(),0)).x(),
                                     r.left(),r.right());
            p.fillRect(QRectF(r.left(),r.top(),edge-r.left(),r.height()),
                       QColor(230,230,230,150));
        }
        if (xmax > points.last().x()) {
            double edge = std::clamp(map(QPointF(points.last().x(),0)).x(),
                                     r.left(),r.right());
            p.fillRect(QRectF(edge,r.top(),r.right()-edge,r.height()),
                       QColor(230,230,230,150));
        }

        auto drawCurve = [&](const QVector<QPointF> &data,
                             const QColor &color, double lineWidth)
        {
            if (overview) {
                p.setPen(QPen(color,lineWidth));
                for (qsizetype i=1;i+1<data.size();++i) {
                    const auto &v=data[i];
                    if (v.x()<xmin || v.x()>xmax || v.y()==0) continue;
                    p.drawLine(map(QPointF(v.x(),0)),map(v));
                }
                return;
            }
            // Draw only the intersection with the calculated grid.
            const double left = std::max(xmin,data.first().x());
            const double right = std::min(xmax,data.last().x());
            if (!(right > left))
                return;

            auto first = std::lower_bound(
                data.cbegin(),data.cend(),left,
                [](const QPointF &v,double x)
                {
                    return v.x() < x;
                });

            auto last = std::upper_bound(
                first,data.cend(),right,
                [](double x,const QPointF &v)
                {
                    return x < v.x();
                });

            QPolygonF samples;

            samples.append(
                QPointF(left,sampleAt(data,left)));

            int bins = std::max(1,int(r.width()*sampleDensity));

            if (last-first <= 2*bins || (!interactive && last-first <= 100000))
            {
                // Keep exact samples for reasonably sized exports. For
                // very large views preserve extrema at export resolution.
                for (auto it=first; it!=last; ++it)
                    samples.append(*it);
            }
            else
            {
                // Preserve minimum and maximum per pixel.
                auto pixel = [&](const QPointF &v)
                {
                    return std::clamp(
                        int(bins*(v.x()-xmin)/span),
                        0,bins-1);
                };

                auto it = first;

                while (it != last)
                {
                    auto begin = it;
                    auto low = it;
                    auto high = it;

                    int bin = pixel(*it);

                    ++it;

                    while (it != last &&
                           pixel(*it) == bin)
                    {
                        if (it->y() < low->y())
                            low = it;

                        if (it->y() > high->y())
                            high = it;

                        ++it;
                    }

                    samples.append(*begin);
                    samples.append(*std::min(low,high));
                    samples.append(*std::max(low,high));
                    samples.append(*(it-1));
                }
            }

            samples.append(
                QPointF(right,sampleAt(data,right)));


            QPainterPath curve;
            bool connected = false;

            for (qsizetype i=1; i<samples.size(); ++i)
            {
                QPointF a = samples[i-1];
                QPointF b = samples[i];

                if ((a.y()>ymax && b.y()>ymax) ||
                    (a.y()<ymin && b.y()<ymin))
                {
                    connected = false;
                    continue;
                }

                bool aInside =
                    a.y()>=ymin && a.y()<=ymax;

                bool bInside =
                    b.y()>=ymin && b.y()<=ymax;

                auto trim = [&](QPointF &v,
                                const QPointF &other)
                {
                    if (v.y()<ymin || v.y()>ymax)
                    {
                        double limit =
                            std::clamp(v.y(),ymin,ymax);

                        double t =
                            (limit-v.y())/
                            (other.y()-v.y());

                        v = QPointF(
                            v.x()+t*(other.x()-v.x()),
                            limit);
                    }
                };

                trim(a,b);
                trim(b,a);

                if (!connected || !aInside)
                    curve.moveTo(map(a));

                curve.lineTo(map(b));
                connected = bInside;
            }

            p.setPen(QPen(color,lineWidth));
            p.drawPath(curve);
        };

        for (const auto &c : components)
            if (c.visible)
                drawCurve(c.data,c.color,1.5);

        if (totalVisible)
            drawCurve(points,curveColor,components.isEmpty() ? 1.5 : 1.8);

        if (interactive && cursorVisible && drag == None)
        {
            p.setPen(QPen(
                QColor(140,140,140),1,Qt::DashLine));

            p.drawLine(
                QPointF(cursorPos.x(),r.top()),
                QPointF(cursorPos.x(),r.bottom()));
        }

        if (interactive && drag == Zoom)
        {

            bool zoomX =
                std::abs(dragEnd.x()-dragStart.x())>5;

            bool zoomY =
                std::abs(dragEnd.y()-dragStart.y())>5;

            QRectF selection;

            if (zoomX || zoomY)
            {
                selection = QRectF(
                    QPointF(
                        zoomX ? std::min(
                            dragStart.x(),dragEnd.x())
                            : r.left(),
                        zoomY ? std::min(
                            dragStart.y(),dragEnd.y())
                            : r.top()),
                    QPointF(
                        zoomX ? std::max(
                            dragStart.x(),dragEnd.x())
                            : r.right(),
                        zoomY ? std::max(
                            dragStart.y(),dragEnd.y())
                            : r.bottom()));
            }

            selection = selection.intersected(r);

            p.fillRect(selection,QColor(30,100,220,45));
            p.setPen(QColor(30,100,220));
            p.drawRect(selection);
        }

        p.restore();
    }
};
