#ifndef SCRIBBLEPROMPTWORKER_H
#define SCRIBBLEPROMPTWORKER_H

#include <QObject>
#include <QStringList>
#include <QMutex>
#include "vtkSmartPointer.h"

class TorchScriptModule;
class LayerMRI;
class vtkImageData;

class ScribblePromptWorker : public QObject
{
  Q_OBJECT
public:
  explicit ScribblePromptWorker(QObject *parent = nullptr);
  ~ScribblePromptWorker();

  void Initialize(const QString& fn)
  {
    emit InitializationTriggered(fn);
  }

  QString GetModelFilename()
  {
    return m_strModelFilename;
  }

  int GetModelDimensions();

  // Torch inference device ("cpu", "mps", "cuda"; SetDevice also takes "auto").
  // SetDevice is queued to the worker thread (safe to call from the GUI while a
  // segmentation runs); the result is reported by DeviceChanged().
  static QStringList GetAvailableDevices();
  void SetDevice(const QString& dev)
  {
    emit DeviceChangeTriggered(dev);
  }
  QString GetDevice();

signals:
  void InitializationTriggered(const QString& fn);
  void ComputeTriggered();
  void ApplyTriggered();
  void ComputeFinished(double elapsed_time);
  void ApplyFinished();
  void ModelLoaded();
  void DeviceChangeTriggered(const QString& dev);
  // device actually in use: after SetDevice(), after loading a model, and after an automatic
  // fallback to the cpu; ok is false if the requested device could not be used
  void DeviceChanged(const QString& dev, bool ok);

public slots:
  void Compute(LayerMRI *mri_ref, LayerMRI* seg, LayerMRI* seeds, int nPlane, int nSlice, double fill_val, bool include_existing, LayerMRI* mri_edit);
  void Apply(LayerMRI *seg, LayerMRI *filled, double fill_val);
  void LoadModel(const QString& fn, int mat_size, bool b3D = false)
  {
    m_b3D = b3D;
    m_nMatSize = mat_size;
    Initialize(fn);
  }
  void Set3D(bool b)
  {
    m_b3D = b;
  }
  void SetMatrixSize(int n)
  {
    m_nMatSize = n;
  }

private slots:
  void DoInitialization(const QString& fn);
  void DoSetDevice(const QString& dev);
  void DoCompute();
  void DoApply();

private:
  vtkImageData* GetResizedMriImage(float* ptr, int* dim, int* x_range, int* y_range, int* z_range, int nMag);
  vtkImageData* GetResizedSeedImage(unsigned char* ptr, int* dim, int* x_range, int* y_range, int* z_range, int nMag);
  void ResizeImageData(float* ptr_in, int nx, int ny, int nz, float* ptr_out, int nx_out, int ny_out, int nz_out);

  LayerMRI* m_seeds;
  LayerMRI* m_ref;
  LayerMRI* m_seg;
  LayerMRI* m_filled;
  LayerMRI* m_curEdit;
  int     m_nInputPlane;
  int     m_nInputSlice;
  double    m_dFillValue;
  bool    m_bIncludeExisting;
  QString m_strModelFilename;
  TorchScriptModule* m_module;
  bool    m_b3D;
  int     m_nMatSize;
  QString m_strDevice;    // copy of m_module's device, readable from the GUI thread
  QMutex  m_mutexDevice;
};

#endif // SCRIBBLEPROMPTWORKER_H
