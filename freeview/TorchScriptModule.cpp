#include "TorchScriptModule.h"
#undef slots
#undef Byte
#include "torch/script.h"
#define slots Q_SLOTS
#include <QDebug>
#include <QElapsedTimer>
#include <QProcessEnvironment>

// Inference device selection:
//   SetDevice("cpu"|"mps"|"cuda"|"auto")  >  env FREEVIEW_TORCH_DEVICE  >  auto
//   auto = mps (Apple GPU), then cuda, then cpu, whichever is available first.

static bool IsDeviceAvailable(const QString& dev)
{
  if (dev == "cpu")  return true;
  // at::hasMPS()/at::hasCUDA() come with torch/script.h (ATen/Context.h) and work with any
  // libtorch build: a cpu-only libtorch simply reports false. No CUDA headers are needed.
  if (dev == "mps")  return at::hasMPS();
  if (dev == "cuda") return at::hasCUDA();
  return false;
}

static QString ResolveDevice(QString req)
{
  req = req.toLower();
  if (req.isEmpty())
    req = QProcessEnvironment::systemEnvironment().value("FREEVIEW_TORCH_DEVICE").toLower();
  if (!req.isEmpty() && req != "auto")
  {
    if (IsDeviceAvailable(req))
      return req;
    qDebug() << "Torch device" << req << "not available, using auto selection";
  }
  if (IsDeviceAvailable("mps"))  return "mps";
  if (IsDeviceAvailable("cuda")) return "cuda";
  return "cpu";
}

static torch::Device ToTorchDevice(const QString& dev)
{
  return torch::Device(dev.toStdString());
}

QStringList TorchScriptModule::GetAvailableDevices()
{
  QStringList list;
  const QStringList candidates = QStringList() << "cpu" << "mps" << "cuda";
  for (const QString& dev : candidates)
  {
    if (IsDeviceAvailable(dev))
      list << dev;
  }
  return list;
}

TorchScriptModule::TorchScriptModule(QObject *parent)
    : QObject(parent), m_bLoaded(false), m_strDevice("cpu")
{
  m_module = new torch::jit::script::Module;
}

bool TorchScriptModule::SetDevice(const QString &dev_in)
{
  QString dev = dev_in.toLower();
  if (dev != "auto" && !IsDeviceAvailable(dev))
  {
    qDebug() << "Torch device" << dev << "is not available";
    return false;
  }
  m_strRequestedDevice = dev;
  QString target = ResolveDevice(dev);
  if (m_bLoaded && target != m_strDevice)
  {
    try {
      ((torch::jit::script::Module*)m_module)->to(ToTorchDevice(target));
    }
    catch (const std::exception& e) {
      qDebug() << "Could not move module to" << target << ":" << e.what();
      return false;
    }
  }
  m_strDevice = target;
  qDebug() << "Torch device set to" << m_strDevice;
  return true;
}

TorchScriptModule::~TorchScriptModule()
{
  delete ((torch::jit::script::Module*)m_module);
}

void TorchScriptModule::Load(const QString &fn)
{
  m_strDevice = ResolveDevice(m_strRequestedDevice);
  try {
    *((torch::jit::script::Module*)m_module) = torch::jit::load(qPrintable(fn), ToTorchDevice(m_strDevice));
  }
  catch (const c10::Error& e) {
    qDebug() << "Could not load module on" << m_strDevice << "- falling back to cpu:" << e.msg().c_str();
    m_strDevice = "cpu";
    *((torch::jit::script::Module*)m_module) = torch::jit::load(qPrintable(fn), ToTorchDevice(m_strDevice));
  }
  ((torch::jit::script::Module*)m_module)->eval();
  m_bLoaded = true;
  qDebug() << "TorchScript module loaded on" << m_strDevice;
}

void FillInTensorFromBuffer(torch::Tensor &t, int n, float *buf_in, int mat_size, bool b3D)
{
  if (b3D)
  {
    auto ptr = t.accessor<float,5>();
    for (int i = 0; i < mat_size; i++)
    {
      for (int j = 0; j < mat_size; j++)
      {
        for (int k = 0; k < mat_size; k++)
        {
          ptr[0][n][k][j][i] = buf_in[k*mat_size*mat_size+j*mat_size+i];
        }
      }
    }
  }
  else
  {
    auto ptr = t.accessor<float,4>();
    for (int i = 0; i < mat_size; i++)
    {
      for (int j = 0; j < mat_size; j++)
      {
        ptr[0][n][j][i] = buf_in[j*mat_size+i];
      }
    }
  }
}

void FillInBufferFromTensor(float *buffer, torch::Tensor &t_in, int n, int mat_size, bool b3D)
{
  if (b3D)
  {
    auto tptr = t_in.accessor<float,5>();
    for (int i = 0; i < mat_size; i++)
    {
      for (int j = 0; j < mat_size; j++)
      {
        for (int k = 0; k < mat_size; k++)
        {
          buffer[k*mat_size*mat_size+j*mat_size+i] = tptr[0][n][k][j][i];
        }
      }
    }
  }
  else
  {
    auto tptr = t_in.accessor<float,4>();
    for (int i = 0; i < mat_size; i++)
    {
      for (int j = 0; j < mat_size; j++)
      {
        buffer[j*mat_size+i] = tptr[0][n][j][i];
      }
    }
  }
}

/*
void TorchScriptModule::Run(QVector<float*> in_ptr, float *output, int mat_size, bool b3D)
{
  try {
    std::vector<torch::jit::IValue> inputs;
    torch::Tensor t;
    if (b3D)
      t = torch::zeros({1, in_ptr.size(), mat_size, mat_size, mat_size});
    else
      t = torch::zeros({1, in_ptr.size(), mat_size, mat_size});
    for (int i = 0; i < in_ptr.size(); i++)
    {
      if (in_ptr[i])
        FillInTensorFromBuffer(t, i, in_ptr[i], mat_size, b3D);
    }
    inputs.push_back(t);
    // Execute the model and turn its output into a tensor.
    torch::Tensor t_out = ((torch::jit::script::Module*)m_module)->forward(inputs).toTensor();
    FillInBufferFromTensor(output, t_out, 0, mat_size, b3D);
  }
  catch (const c10::Error& e) {
    qDebug() << "error running the module\n";
  }
  emit Finished();
}
*/

torch::Tensor ToIndexTensorFromBuffer(float *buffer, int mat_size, bool b3D)
{
  std::vector<int64_t> idx;
  int nsize = mat_size * mat_size * (b3D?mat_size:1);
  for (int i = 0; i < nsize; i++)
  {
    if (buffer[i] == 1)
      idx.push_back(i);
  }
  return torch::tensor(idx, torch::kLong);
}

static void RunOnDevice(torch::jit::script::Module* module, const torch::Device& device,
                        QVector<float*> in_ptr, float *output, int mat_size, bool b3D)
{
  {
    // tensors are filled on the cpu (accessor<>), moved to `device` for inference,
    // and the result is moved back to the cpu before reading it out
    torch::NoGradGuard no_grad;
    std::vector<torch::jit::IValue> inputs;
    torch::Tensor t;
    if (b3D)
    {
      t = torch::zeros({1, 1, mat_size, mat_size, mat_size});
      FillInTensorFromBuffer(t, 0, in_ptr[0], mat_size, b3D);
      inputs.push_back(t.to(device));

      torch::Tensor pos_idx = ToIndexTensorFromBuffer(in_ptr[2], mat_size, b3D);
      inputs.push_back(pos_idx.to(device));
      torch::Tensor neg_idx = ToIndexTensorFromBuffer(in_ptr[3], mat_size, b3D);
      inputs.push_back(neg_idx.to(device));
      // Execute the model and turn its output into a tensor.
      torch::Tensor logits = module->forward(inputs).toTensor();
      torch::Tensor t_out = logits.argmax(1, true).to(torch::kFloat32).to(torch::kCPU).contiguous();
      FillInBufferFromTensor(output, t_out, 0, mat_size, b3D);
    }
    else
    {
      t = torch::zeros({1, in_ptr.size(), mat_size, mat_size});
      for (int i = 0; i < in_ptr.size(); i++)
      {
        if (in_ptr[i])
          FillInTensorFromBuffer(t, i, in_ptr[i], mat_size, b3D);
      }
      inputs.push_back(t.to(device));
      // Execute the model and turn its output into a tensor.
      torch::Tensor t_out = module->forward(inputs).toTensor()
                              .to(torch::kCPU).contiguous();
      FillInBufferFromTensor(output, t_out, 0, mat_size, b3D);
    }
  }
}

void TorchScriptModule::Run(QVector<float*> in_ptr, float *output, int mat_size, bool b3D)
{
  torch::jit::script::Module* module = (torch::jit::script::Module*)m_module;
  QElapsedTimer timer;
  timer.start();
  try {
    RunOnDevice(module, ToTorchDevice(m_strDevice), in_ptr, output, mat_size, b3D);
    qDebug() << "TorchScript inference on" << m_strDevice << "took" << timer.elapsed() << "ms";
  }
  catch (const std::exception& e) {   // c10::Error and TorchScript interpreter errors (std::runtime_error)
    qDebug() << "TorchScript inference on" << m_strDevice << "failed:" << e.what();
    if (m_strDevice != "cpu")
    {
      // e.g. a model traced on cpu with hard-wired cpu tensors: move it to the cpu and retry once
      qDebug() << "Retrying on cpu";
      try {
        m_strDevice = "cpu";
        module->to(ToTorchDevice(m_strDevice));
        timer.restart();
        RunOnDevice(module, ToTorchDevice(m_strDevice), in_ptr, output, mat_size, b3D);
        qDebug() << "TorchScript inference on cpu took" << timer.elapsed() << "ms";
      }
      catch (const std::exception& e2) {
        qDebug() << "TorchScript inference on cpu failed:" << e2.what();
      }
    }
  }
  emit Finished();
}

// guess the dimension of the module
//    3 => 3D
//    2 => 2D
//    0 => unknown
int TorchScriptModule::GetDimensions()
{
  bool has2d = false;
  for (const auto& p : ((torch::jit::script::Module*)m_module)->named_parameters(true))
  {
    if (p.value.dim() == 5) return 3;
    if (p.value.dim() == 4) has2d = true;
  }
  return has2d ? 2 : 0;
}
