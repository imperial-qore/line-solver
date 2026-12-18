/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.cli;

import jline.io.ErrorId;
import jline.io.LineException;
import jline.io.LineInputException;
import jline.lang.Model;
import org.java_websocket.WebSocket;
import org.java_websocket.handshake.ClientHandshake;
import org.java_websocket.server.WebSocketServer;

import java.io.IOException;
import java.net.InetSocketAddress;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * LineWebSocketServer is a WebSocket server that receives client connections, processes incoming messages,
 * and interacts with the LINE Solver. It handles both text and binary messages and can be started
 * on a specified port or host and port.
 */
public class LineWebSocketServer extends WebSocketServer {

    public String message;

    /**
     * Constructs a new LineWebSocketServer instance on the specified port.
     *
     * @param port the port on which the server will listen.
     */
    public LineWebSocketServer(int port) {
        super(new InetSocketAddress(port));
    }

    /**
     * Constructs a new LineWebSocketServer instance on the specified host and port.
     *
     * @param host the hostname or IP address on which the server will listen.
     * @param port the port on which the server will listen.
     */
    public LineWebSocketServer(String host, int port) {
        super(new InetSocketAddress(host, port));
    }

    /**
     * Constructs a new LineWebSocketServer instance with a specified address.
     *
     * @param address the address on which the server will listen.
     */
    public LineWebSocketServer(InetSocketAddress address) {
        super(address);
    }

    /**
     * The main method, which serves as the entry point for the server application.
     * It initializes and starts the server on a specified port.
     *
     * @param args command-line arguments (currently unused).
     */
    public static void main(String[] args) {
//        int serverPort = 5863;
//
//        LineWebSocketServer server = new LineWebSocketServer(serverPort);
//        server.run();
        try {
            String ret = LineCLI.parseArgs(args);
            if (ret != null) {
                System.out.println(ret);
            }
        } catch (IOException e) {
            line_error(mfilename(new Object(){}), "IOException: Failed to read file.");
        }
    }

    /**
     * Called when a connection is closed.
     *
     * @param conn   the WebSocket connection.
     * @param code   the status code indicating the reason for closure.
     * @param reason a textual description of the reason for closure.
     * @param remote indicates whether the connection was closed by the remote host.
     */
    @Override
    public void onClose(WebSocket conn, int code, String reason, boolean remote) {
        System.out.printf("%s%n", reason);
    }

    /**
     * Called when an error occurs.
     *
     * @param conn the WebSocket connection.
     * @param ex   the exception that was thrown.
     */
    @Override
    public void onError(WebSocket conn, Exception ex) {
        ex.printStackTrace();
    }

    /**
     * Called when a message is received from a client.
     * Processes the message, saves the client data to a temporary file,
     * and invokes the LINE Solver with the specified arguments.
     *
     * @param conn    the WebSocket connection.
     * @param message the message received from the client.
     */
    @Override
    public void onMessage(WebSocket conn, String message) {
        String reply;
        try {
            String[] parts = message.split("\n", 2);
            String[] args = parts[0].trim().split(",", -1);
            if (parts.length != 2 || args.length < 2) {
                throw new LineInputException(ErrorId.input("Format"), "Expected CLI arguments and a model.");
            }
            Path model = Files.createTempFile("linetmp", null);
            try (java.io.Closeable cleanup = () -> Files.deleteIfExists(model)) {
                Files.write(model, parts[1].getBytes(StandardCharsets.UTF_8));
                args[0] = "--file";
                args[1] = model.toString();
                reply = LineCLI.parseArgs(args);
                if (reply == null) {
                    throw new LineInputException(ErrorId.input("Argument"), "Invalid solve arguments.");
                }
            }
        } catch (IOException e) {
            reply = errorReply(ErrorId.external("WebSocket"), e.getMessage());
        } catch (RuntimeException e) {
            reply = errorReply(LineException.errorIdOf(e), e.getMessage());
        }
        sendAndClose(conn, reply);
    }

    private static String errorReply(ErrorId id, String message) {
        return "Error: [" + id + "] " + message;
    }

    private static void sendAndClose(WebSocket conn, String reply) {
        try {
            conn.send(reply);
        } finally {
            conn.close();
        }
    }

    /**
     * Called when a binary message is received from a client. The protocol is
     * text-only (JSON), so a binary frame is refused with an
     * {@code unsupported:Format} error reply and the connection is closed.
     *
     * @param conn    the WebSocket connection.
     * @param message the binary message received from the client.
     */
    @Override
    public void onMessage(WebSocket conn, ByteBuffer message) {
        sendAndClose(conn, errorReply(ErrorId.unsupported("Format"), "Expected a text message."));
    }

    /**
     * Called when a new client connection is opened.
     *
     * @param conn      the WebSocket connection.
     * @param handshake the client handshake data.
     */
    @Override
    public void onOpen(WebSocket conn, ClientHandshake handshake) {
        System.out.println("New connection to " + conn.getRemoteSocketAddress());
    }

    /**
     * Called when the server is started.
     * Prints the server's address and port to the console.
     */
    @Override
    public void onStart() {
        System.out.println("--------------------------------------------------------------------");
        System.out.println("LINE Solver - Command Line Interface");
        System.out.println("Copyright (c) 2012-2026, QORE group, Imperial College London");
        System.out.printf("Version %s. All rights reserved.%n", new Model("").getVersion());
        System.out.println("--------------------------------------------------------------------");
        System.out.printf("Running in server mode on %s.%n", this.getAddress());
        System.out.println("Enter Q to stop the server at any time.");
    }
}
