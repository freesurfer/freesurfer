/*
 * Original Author: Ruopeng Wang
 *
 * Copyright © 2021 The General Hospital Corporation (Boston, MA) "MGH"
 *
 * Terms and conditions for use, reproduction, distribution and contribution
 * are found in the 'FreeSurfer Software License Agreement' contained
 * in the file 'LICENSE' found in the FreeSurfer distribution, and here:
 *
 * https://surfer.nmr.mgh.harvard.edu/fswiki/FreeSurferSoftwareLicense
 *
 * Reporting: freesurfer@nmr.mgh.harvard.edu
 *
 */
#ifndef TOOLWINDOWEDIT_H
#define TOOLWINDOWEDIT_H

#include "UIUpdateHelper.h"
#include <QWidget>
#include <QList>
#include <QThread>

namespace Ui
{
class ToolWindowEdit;
}

class ScribblePromptWorker;

class ToolWindowEdit : public QWidget, public UIUpdateHelper
{
  Q_OBJECT

public:
  explicit ToolWindowEdit(QWidget *parent = 0);
  ~ToolWindowEdit();

public slots:
  void UpdateWidgets();
  void UpdateReconMode();

protected slots:
  void OnIdle();
  void OnEditMode( QAction* act );
  void OnComboReference(int sel);
  void OnLineEditContourValue(const QString& strg);
  void OnLineEditSmoothSD(const QString& strg);
  void OnDrawRangeChanged(const QString& strg);
  void OnExcludeRangeChanged(const QString& strg);
  void OnReplaceLabel();
  void OnCheckReconEditing(bool bRecon);
  void OnLineEditFillValue(const QString& strg);
  void OnLineEditEraseValue(const QString& strg);

  void OnEraseRangeChanged(const QString& strg);
  void OnEraseExcludeRangeChanged(const QString& strg);

  void OnButtonGeoSegClear();
  void OnButtonGeoSegGo();
  void OnButtonGeoSegClearFilling();
  void OnButtonGeoSegApply();
  void OnButtonGeoSegUndo();
  void OnColorPickerGeoSeg(const QColor& color);
  void OnSliderGeoOpacity(int nVal);
  void OnButtonGeoSegAbort();
  void OnGeoSegProgress(double val);

  void OnSegFinished(double time);
  void OnComboSPModel(int nSel);

  void OnComboSPMatrixSize(int nSel);
  void OnComboSPDimension(int nSel);

  void OnModelLoaded();

  void SetSPDevice(const QString& str);
  void OnScribbleDeviceChanged(const QString& dev, bool ok);

protected:
  virtual void showEvent(QShowEvent *);

private:
  void LoadSPModel(const QString& fn);

  Ui::ToolWindowEdit *ui;

  bool m_bToUpdateWidgets;
  QList<QWidget*>  m_widgetsBrushSize;
  QList<QWidget*>  m_widgetsReference;
  QList<QWidget*>  m_widgetsTolerance;
  QList<QWidget*>  m_widgetsConstrain;
  QList<QWidget*>  m_widgetsSmooth;
  QList<QWidget*>  m_widgetsContour;
  QList<QWidget*>  m_widgetsSeg;
  QList<QWidget*>  m_widgetsGeoSegOnly;
  QList<QWidget*>  m_widgetsScribbleOnly;

  ScribblePromptWorker* m_scribble;
  QThread   m_threadScribble;
};

#endif // TOOLWINDOWEDIT_H
