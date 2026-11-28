/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.nodes;

import jline.lang.Network;
import jline.lang.sections.LogTunnel;

import java.io.File;
import java.io.Serializable;

/**
 * A node that logs passage of jobs
 */
public class Logger extends Node implements Serializable {

    public String fileName;
    public String filePath;
    protected Network model;
    /*
     * Default column flags, the ones MATLAB's Logger constructor sets
     * (Logger.m): timestamp, job id and job class on, the rest off. LineModelIO
     * omits a flag equal to its default and restores the default when the key is
     * absent, so it reads these constants rather than repeating them. Before
     * 2026-11-14 every flag defaulted to false here, so a JAR-built Logger wrote
     * no columns that MATLAB's would.
     */
    public static final boolean DEFAULT_START_TIME = false;
    public static final boolean DEFAULT_LOGGER_NAME = false;
    public static final boolean DEFAULT_TIMESTAMP = true;
    public static final boolean DEFAULT_JOB_ID = true;
    public static final boolean DEFAULT_JOB_CLASS = true;
    public static final boolean DEFAULT_TIME_SAME_CLASS = false;
    public static final boolean DEFAULT_TIME_ANY_CLASS = false;

    boolean wantStartTime = DEFAULT_START_TIME;
    boolean wantLoggerName = DEFAULT_LOGGER_NAME;
    boolean wantTimestamp = DEFAULT_TIMESTAMP;
    boolean wantJobID = DEFAULT_JOB_ID;
    boolean wantJobClass = DEFAULT_JOB_CLASS;
    boolean wantTimeSameClass = DEFAULT_TIME_SAME_CLASS;
    boolean wantTimeAnyClass = DEFAULT_TIME_ANY_CLASS;

    public Logger(Network model, String name, String logfile) {
        super("Logger");
        this.setName(name);
        this.setModel(model);
        model.addNode(this);
        this.model = model;

        // Set up LogTunnel as the server section
        this.server = new LogTunnel();
        
        // Initialize input/output sections (required by JMT)
        // These are already initialized in parent Node constructor

        // Split logfile into path and name
        File file = new File(logfile);
        this.fileName = file.getName();
        this.filePath = file.getParent();
        if (this.filePath == null) {
            this.filePath = "";
        }
        if (!this.filePath.endsWith(File.separator) && !this.filePath.isEmpty()) {
            this.filePath += File.separator;
        }
    }

    public String getFileName() {
        return fileName;
    }

    public String getFilePath() {
        return filePath;
    }

    public boolean getJobClass() {
        return wantJobClass;
    }

    public void setJobClass(boolean value) {
        wantJobClass = value;
    }

    public boolean getJobID() {
        return wantJobID;
    }

    public void setJobID(boolean value) {
        wantJobID = value;
    }

    public boolean getLoggerName() {
        return wantLoggerName;
    }

    public void setLoggerName(boolean value) {
        wantLoggerName = value;
    }

    @Override
    public Network getModel() {
        return this.model;
    }

    public boolean getStartTime() {
        return wantStartTime;
    }

    public void setStartTime(boolean value) {
        wantStartTime = value;
    }

    public boolean getTimeAnyClass() {
        return wantTimeAnyClass;
    }

    public void setTimeAnyClass(boolean value) {
        wantTimeAnyClass = value;
    }

    public boolean getTimeSameClass() {
        return wantTimeSameClass;
    }

    public void setTimeSameClass(boolean value) {
        wantTimeSameClass = value;
    }

    public boolean getTimestamp() {
        return wantTimestamp;
    }

    public void setTimestamp(boolean value) {
        wantTimestamp = value;
    }

}
