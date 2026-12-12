#pragma once

#include <QtWidgets>
#include <cmath>

// All numeric editors in SpinSpec use the C locale. Keep the configured
// decimal precision and range, but do not pad the visible text with zeros.
class CompactDoubleSpinBox : public QDoubleSpinBox
{
public:
    explicit CompactDoubleSpinBox(QWidget *parent = nullptr)
        : QDoubleSpinBox(parent)
    {
        setLocale(QLocale::c());
    }

protected:
    QString textFromValue(double value) const override
    {
        QString text = QString::number(value, 'f', decimals());
        if (text.contains(QLatin1Char('.')))
        {
            while (text.endsWith(QLatin1Char('0')))
                text.chop(1);
            if (text.endsWith(QLatin1Char('.')))
                text.chop(1);
        }
        return text == QStringLiteral("-0")
            ? QStringLiteral("0") : text;
    }
};

struct SSIsotopePreset
{
    const char *name;
    double gamma;
};

enum SSIsotopeId { SS_H1, SS_C13, SS_N15, SS_F19, SS_SI29, SS_P31 };

// Spin-1/2 presets from the web interface. Use Desktop's established
// higher-precision proton reference rather than the rounded web value.
inline constexpr SSIsotopePreset ssIsotopePresets[] = {
    {"1H",    42.57747892},
    {"13C",   10.708},
    {"15N",   -4.316},
    {"19F",   40.053},
    {"29Si",  -8.465},
    {"31P",   17.235}
};
inline constexpr int ssIsotopeCount =
    int(sizeof(ssIsotopePresets)/sizeof(ssIsotopePresets[0]));

// Same approximate identification tolerance as the web isotope hint.
// This never changes a model's numerical gamma.
inline int ssIsotopeIndex(double gamma)
{
    if (!std::isfinite(gamma))
        return -1;
    for (int i = 0; i < ssIsotopeCount; ++i)
        if (std::abs(gamma-ssIsotopePresets[i].gamma) < 0.025)
            return i;
    return -1;
}

inline int ssIsotopeForCell(const QTableWidgetItem *item)
{
    if (!item)
        return -1;
    QString text = item->text().trimmed();
    text.replace(',', '.');
    bool ok = false;
    const double gamma = text.toDouble(&ok);
    return ok ? ssIsotopeIndex(gamma) : -1;
}

// Logical columns 0,1,2 remain gamma, shift and group. The isotope
// selector is column 3 (displayed first by the main window).
inline void ssRefreshIsotopeCell(QTableWidget *table, int row)
{
    auto *combo = qobject_cast<QComboBox *>(table->cellWidget(row, 3));
    if (!combo)
    {
        combo = new QComboBox(table);
        combo->addItem("Custom...");
        for (int i = 0; i < ssIsotopeCount; ++i)
        {
            const auto &preset = ssIsotopePresets[i];
            combo->addItem(QString::fromLatin1(preset.name));
            combo->setItemData(i+1,
                QString::number(preset.gamma, 'g',
                    QLocale::FloatingPointShortest) + " MHz/T",
                Qt::ToolTipRole);
        }
        combo->setToolTip(
            "Select an isotope to set gamma, or edit gamma directly. "
            "The displayed isotope hint does not change existing gamma.");
        table->setCellWidget(row, 3, combo);

        // activated, not currentIndexChanged: only a user's explicit
        // choice can modify the numeric model parameter.
        QObject::connect(combo, &QComboBox::activated, table,
            [table, combo, row](int index)
            {
                if (row >= table->rowCount() ||
                    table->cellWidget(row, 3) != combo)
                    return;
                auto *gamma = table->item(row, 0);
                if (!gamma)
                    return;

                if (index == 0)
                {
                    // Custom is an action: retain the current value and
                    // open the existing numeric cell for manual editing.
                    {
                        QSignalBlocker blocker(combo);
                        combo->setCurrentIndex(ssIsotopeForCell(gamma)+1);
                    }
                    table->setCurrentCell(row, 0);
                    table->setFocus();
                    table->editItem(gamma);
                    return;
                }
                if (index < 1 || index > ssIsotopeCount)
                    return;

                // cellChanged triggers the existing group refresh and
                // invalidates the cached spectrum, just as manual editing.
                gamma->setText(QString::number(
                    ssIsotopePresets[index-1].gamma, 'g',
                    QLocale::FloatingPointShortest));
            });
    }

    // Loading, resizing or editing a model only updates the visual hint.
    QSignalBlocker blocker(combo);
    combo->setCurrentIndex(ssIsotopeForCell(table->item(row, 0))+1);
}
