test_that('kinf_collect returns the job while Slurm does not list it yet', {
	bin = withr::local_tempdir()
	for (command in c('sacct', 'squeue')){
		writeLines(c('#!/bin/bash', 'exit 0'), file.path(bin, command))
		Sys.chmod(file.path(bin, command), '755')
	}
	withr::local_envvar(PATH = paste(bin, Sys.getenv('PATH'), sep = ':'))
	job = structure(list(job_id = '123', workdir = withr::local_tempdir(), backend = 'slurm'),
		class = 'kinf_job')
	expect_message(result <- kinf_collect(job), 'does not list job 123')
	expect_identical(result, job)
})
