
I have gone back and forth a little. And I think I have decided on the following.

I don't have a strong reason for the cloglog anymore. It used to be that segment hazards pool easily to one person hazard, but I think I prefer the logit link and people also know logistic regression better. 

My main question is association. I have two models bifurcation and curvature model, so the main results are the two likelihood ratio tests and the odds ratios per SD with 95% CIs. Secondly I'll have the prediction question and use a 10-fold cross-validation split by person and repeated 50 times. For the curvature model, each segment risk is judged against that segment's own outcome, not whether the person develops plaque anywhere. The C-statistic there only compares the same segment in two participants, since different segments are mostly told apart by their segment intercepts.

I have also added a secondary curvature profile model (FPCA) in the proximal and mid LAD, with its own likelihood ratio test per segment, beyond the risk factors and the average curvature.

Does this sound good to you?

I'm also unsure about one thing. You suggested a model without the person random intercept for the predictions. Right now I use the mixed model for curvature for both the test and the predictions. When I predict for a person who was left out of the fit, I average the segment risk over the distribution of the random intercept. That way, one model gives both the likelihood ratio test and the predictions. Would you still advise me to fit a GLM for the predictions?

I have attached part of the thesis for the details. If you have time to read the Technical Background and 6.4 Statistical Model and Evaluation in Methodology, it would be amazing. But these inputs have already been so valuable!!

Best regards,
Mathilde
