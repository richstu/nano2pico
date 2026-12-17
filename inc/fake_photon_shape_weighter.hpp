#ifndef H_FAKE_PHOTON_SHAPE_WEIGHTER
#define H_FAKE_PHOTON_SHAPE_WEIGHTER

#include <string>
#include <vector>

/*!\class FakePhotonShapeWeighter
 virtual class to allow for polymorphism between weighters for different years
 */
class FakePhotonShapeWeighter {
public: 
  virtual ~FakePhotonShapeWeighter() = default;
  virtual float evaluate(std::vector<float> input) const = 0;
  /*!\brief normalization that preserves the yield in each fake photon SF bin,
     applied on top of the (clipped) DNN weight
   */
  virtual float norm_factor(bool isjet, float pt, float abseta) const = 0;
};

/*!\class fakeshape2426_weighter
 class containing DNN such as one produced by TensorFlow. One network is used
 for 2024-2026, with a separate normalization for each year
 */
class fakeshape2426_weighter : public FakePhotonShapeWeighter {
public:
  /*!\brief Standard constructor for initializing DNN
     \param[in] year  "2024", "2025", or "2026", throws otherwise
   */
  explicit fakeshape2426_weighter(const std::string &year);

  enum class ActivationType{relu, elu, sigmoid};

  /*!\brief evaluates DNN score at a point input: photon pt, |eta|, ID MVA, 
     and sigmaE/E
   */
  float evaluate(std::vector<float> input) const;

  /*!\brief normalization in the bins of the fake photon SF (w_fakephoton). 
     isjet is photon_hardprocess, as in EventWeighter::FakePhotonSF
   */
  float norm_factor(bool isjet, float pt, float abseta) const;

private:
  std::vector<float> scale(std::vector<float> input) const;
  float dot_product(std::vector<float> x, std::vector<float> y) const;
  float relu(float x) const;
  float elu(float x) const;
  float sigmoid(float x) const;
  unsigned find_bin(float x, const std::vector<double> &edges) const;

  unsigned n_layer;
  unsigned n_input;
  std::vector<float> scale_lamb;
  std::vector<float> scale_mean;
  std::vector<float> scale_stdv;
  std::vector<unsigned> n_unit;
  std::vector<fakeshape2426_weighter::ActivationType> activation_type;
  std::vector<std::vector<std::vector<float>>> weight;
  std::vector<std::vector<float>> bias;
  std::vector<double> norm_pt_edges;
  std::vector<double> norm_abseta_edges;
  std::vector<std::vector<std::vector<float>>> norm;
};

#endif
