#pragma once

#include <QtWidgets>
#include <QMouseEvent>
#include <QWheelEvent>
#include <QPainterPath>
#include <cmath>
#include <algorithm>

class SpectrumView : public QLabel
{
    QVector<QPointF> points;
    QColor curveColor{30,90,190};
    QString curveLabel = "NMR spectrum";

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
        double span = std::clamp(
            hi-lo, fullTop*1e-8, fullTop*100);

        ymin = std::max(0.0, lo);
        ymax = ymin + span;
        yZoomed = true;

        update();
    }

    double intensityAt(double x) const
    {
        auto it = std::lower_bound(
            points.cbegin(), points.cend(), x,
            [](const QPointF &v, double f)
            {
                return v.x() < f;
            });

        if (it == points.cbegin())
            return points.first().y();

        if (it == points.cend())
            return points.last().y();

        const auto &a = *(it-1);
        const auto &b = *it;

        double t = (x-a.x())/(b.x()-a.x());

        return a.y()+t*(b.y()-a.y());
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

    void resetZoom()
    {
        if (points.isEmpty())
            return;

        xmin = points.first().x();
        xmax = points.last().x();
        ymin = 0;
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

    bool loadCsv(const QString &path,
                 bool preserveZoom = false,
                 double intensityScale = 1.0)
    {
        bool keep = preserveZoom && hasSpectrum();

        bool keepX = keep &&
            (xmin > points.first().x() ||
             xmax < points.last().x());

        bool keepY = keep && yZoomed;

        double oldXmin = xmin;
        double oldXmax = xmax;
        double oldYmin = ymin;
        double oldYmax = ymax;

        QFile file(path);

        if (!file.open(
            QIODevice::ReadOnly | QIODevice::Text))
            return false;

        if (file.readLine().trimmed() !=
            "frequency_hz,intensity")
            return false;

        QVector<QPointF> data;
        double peak = 0;

        while (!file.atEnd())
        {
            auto line = file.readLine().trimmed();
            auto parts = line.split(',');

            if (parts.size() != 2)
                return false;

            bool okX, okY;

            double x = parts[0].toDouble(&okX);
            double y = parts[1].toDouble(&okY);
            y *= intensityScale;

            if (!okX || !okY ||
                !std::isfinite(x) ||
                !std::isfinite(y) ||
                x < 0 || y < 0 ||
                (!data.isEmpty() &&
                 x <= data.last().x()))
                return false;

            data.append(QPointF(x,y));
            peak = std::max(peak,y);
        }

        if (data.size() < 2)
            return false;

        points.swap(data);
        fullTop = peak > 0 ? peak*1.08 : 1.0;

        QLabel::setText(QString());

        resetButton->show();
        resetZoom();

        if (keepX &&
            oldXmax > points.first().x() &&
            oldXmin < points.last().x())
            setXRange(oldXmin, oldXmax);

        if (keepY)
        {
            ymin = oldYmin;
            ymax = oldYmax;
            yZoomed = true;
        }

        update();
        return true;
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

        double steps = event->angleDelta().y()/120.0;

        if (steps == 0)
            steps = event->pixelDelta().y()/60.0;

        steps = std::clamp(steps,-20.0,20.0);

        double factor = std::pow(1.25,-steps);

        if (event->modifiers() & Qt::ShiftModifier)
        {
            double y = axisIntensityAt(
                event->position().y());

            double t = (y-ymin)/(ymax-ymin);
            double span = (ymax-ymin)*factor;

            setYRange(y-t*span,
                      y+(1-t)*span);
        }
        else
        {
            double x = frequencyAt(
                event->position().x());

            double t = (x-xmin)/(xmax-xmin);

            double span = points.last().x()
                        - points.first().x();

            double minSpan = std::min(
                span,
                2*(points[1].x()-points[0].x()));

            double w = std::clamp(
                (xmax-xmin)*factor,
                minSpan, span);

            setXRange(x-t*w, x+(1-t)*w);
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
        {
            double dx =
                (dragEnd.x()-dragStart.x())
                *(panMax-panMin)/r.width();

            setXRange(panMin-dx,panMax-dx);
        }

        update();
    }

    void mouseReleaseEvent(QMouseEvent *event) override
    {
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

            if (std::abs(a-b) > 5)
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

        p.fillRect(rect(),Qt::white);
        p.setRenderHint(QPainter::Antialiasing);

        QRectF r = plotRect();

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
                QRectF(0,y-10,76,20),
                Qt::AlignRight | Qt::AlignVCenter,
                QString::number(ymin+(ymax-ymin)*t,'g',6));
        }

        p.setPen(Qt::black);
        p.drawRect(r);

        p.drawText(
            QRectF(r.left(),r.bottom()+27,
                   r.width(),20),
            Qt::AlignCenter,"Frequency (Hz)");

        QString info = curveLabel;

        if (cursorVisible)
        {
            double f = frequencyAt(cursorPos.x());

            info = curveLabel + QString(" | %1 Hz | I: %2")
                .arg(f,0,'f',std::max(3,decimals))
                .arg(intensityAt(f),0,'g',6);
        }

        p.drawText(
            QRectF(r.left(),5,
                   std::max(1.0,r.width()-70),25),
            Qt::AlignLeft | Qt::AlignVCenter,
            info);

        // Select visible spectrum samples.
        auto first = std::lower_bound(
            points.cbegin(),points.cend(),xmin,
            [](const QPointF &v,double x)
            {
                return v.x() < x;
            });

        auto last = std::upper_bound(
            first,points.cend(),xmax,
            [](double x,const QPointF &v)
            {
                return x < v.x();
            });

        QPolygonF samples;

        samples.append(
            QPointF(xmin,intensityAt(xmin)));

        int bins = std::max(1,int(r.width()));

        if (last-first <= 2*bins)
        {
            // At high zoom draw original samples.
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
            QPointF(xmax,intensityAt(xmax)));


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

        p.save();
        p.setClipRect(r);

        p.setPen(QPen(curveColor,1.5));
        p.drawPath(curve);

        if (cursorVisible && drag == None)
        {
            p.setPen(QPen(
                QColor(140,140,140),1,Qt::DashLine));

            p.drawLine(
                QPointF(cursorPos.x(),r.top()),
                QPointF(cursorPos.x(),r.bottom()));
        }

        if (drag == Zoom)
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
