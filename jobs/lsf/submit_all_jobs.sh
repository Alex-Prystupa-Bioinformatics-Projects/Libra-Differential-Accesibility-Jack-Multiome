#!/bin/bash
set -euo pipefail

bsub < jobs/lsf/job_pseudo_d2_fake.lsf
bsub < jobs/lsf/job_pseudo_d6.lsf
bsub < jobs/lsf/job_pseudo_d6_fake.lsf
bsub < jobs/lsf/job_pseudo_d30.lsf

bsub < jobs/lsf/job_wilcox_tfidf_d2.lsf
bsub < jobs/lsf/job_wilcox_tfidf_d6.lsf
bsub < jobs/lsf/job_wilcox_tfidf_d30.lsf

bsub < jobs/lsf/job_lr_tfidf_d2.lsf
bsub < jobs/lsf/job_lr_tfidf_d6.lsf
bsub < jobs/lsf/job_lr_tfidf_d30.lsf
