# ZERO-SHOT AND FEW-SAMPLE UNSUPERVISED DOMAIN ADAPTATION OF URBAN CANOPY PREDICTION

This is the code used for the paper entitled: EXPLORING SELECTIVE IMAGE MATCHING METHODS FOR ZERO-SHOT AND FEW-SAMPLE UNSUPERVISEDDOMAIN ADAPTATION OF URBAN CANOPY PREDICTION [https://arxiv.org/abs/2404.10626](https://arxiv.org/abs/2404.10626)

### Abstract
We explore simple methods for adapting a trained multi-task UNet which predicts canopy cover and height to a new geographic setting using remotely sensed data without the need of training a domain-adaptive classifier and extensive fine-tuning. Extending previous research, we followed a selective alignment process to identify similar images in the two geographical domains and then tested an array of data-based unsupervised domain adaptation approaches in a zero-shot setting as well as with a small amount of fine-tuning. We find that the selective aligned data-based image matching methods produce promising results in a zero-shot setting, and even more so with a small amount of fine-tuning. These methods outperform both an untransformed baseline and a popular data-based image-to-image translation model. The best performing methods were pixel distribution adaptation and fourier domain adaptation on the canopy cover and height tasks respectively.

### Data Used
The amount of data used in this paper is relatively large, so while of the data is open and freely available, retreiving the data will be left as an excercise for any reader wishing to replicate the paper. Links for the data can be found in the paper.
